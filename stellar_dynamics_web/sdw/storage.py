from .paths import APP, RUNTIME, RUNS, inside_app
from .common import read_json, write_json, utcnow, fingerprint
from .fields import FIELDS
import os
import io
import sys
import uuid
import shutil
import zipfile
import subprocess
import importlib.metadata
import copy
import threading
import numpy as np
import pandas as pd
from pathlib import Path
from datetime import datetime, timezone
from itertools import count

LOCK = RUNTIME / "active_job.json"
SUMMARY_COLUMNS = ("variable","p50","error_minus","error_plus","error","p16","p84",
                   "meaning","unit","distance_source","aliases","n_valid","n_total","status")


def normalize_summary(frame):
    """Use the current table schema in memory; never rewrite historical CSVs."""
    if "variable" in frame:
        frame = frame.loc[~frame["variable"].isin(["action_jphi"])]
    frame = frame.drop(columns="interval", errors="ignore")
    for previous, current in (("error_lo", "error_minus"), ("error_hi", "error_plus")):
        if previous in frame:
            if current in frame:
                frame = frame.drop(columns=previous)
            else:
                frame = frame.rename(columns={previous: current})
    if {"variable", "meaning"}.issubset(frame.columns):
        for field in ("vPhi", "jphi"):
            frame.loc[frame["variable"] == field, "meaning"] = FIELDS[field][0]
    if {"p16","p84"}.issubset(frame.columns):
        frame["error"]=(frame["p84"]-frame["p16"])/2
    columns=[key for key in SUMMARY_COLUMNS if key in frame]
    return frame.loc[:,columns+[key for key in frame if key not in SUMMARY_COLUMNS]]


def summarize(samples,branch):
    rows=[]
    for key in FIELDS:
        if key not in samples:
            continue
        values = np.asarray(samples[key],dtype=float)
        good = values[np.isfinite(values)]
        lo,med,hi = np.percentile(good,[16,50,84]) if len(good) else [np.nan]*3
        meaning,unit,aliases=FIELDS[key]
        rows.append(dict(variable=key,meaning=meaning,aliases=aliases,unit=unit,distance_source=branch,
                         p16=lo,p50=med,p84=hi,error_minus=med-lo,error_plus=hi-med,n_valid=len(good),n_total=len(values),
                         status="ok" if len(good)==len(values) else "部分或全部样本无定义；见逐行状态"))
    return normalize_summary(pd.DataFrame(rows))


def dependency_versions():
    out={"python":sys.version,"executable":sys.executable}
    for key in ["numpy","scipy","pandas","astropy","agama","pyarrow","requests","streamlit","plotly","gaiadr3-zeropoint"]:
        try:
            out[key]=importlib.metadata.version(key)
        except importlib.metadata.PackageNotFoundError:
            out[key]="not installed"
    return out


def validate_config(config):
    from .common import source_id, number
    from .sampling import generate_samples
    from .potentials import parse_custom
    source_id(config["target"]["source_id"])
    solar=config["solar"]
    if any(number(solar.get(k)) is None for k in ["R0","z0","U","V","W"]) or solar["R0"]<=0:
        raise ValueError("太阳参数必须有限，R0 必须为正")
    if config["final_rv"].get("method")=="distribution_prior":
        from .rv_prior import validate_prior
        validate_prior(config["final_rv"]["prior"],config["target"],solar)
    if config["potential"]["name"]=="自定义":
        parse_custom(config["potential"]["ini_text"])
    if config["distance_mode"]=="all" and config["n_samples"]!=10000:
        raise ValueError("距离 all 模式必须为每个有效分支单独执行 10000 次")
    if not config["branches"]:
        raise ValueError("没有有效距离分支")
    keys=[d["key"] for d in config["branches"]]
    if len(set(keys))!=len(keys):
        raise ValueError("距离分支 key 重复")
    if not isinstance(config["seed"],int) or not 0<=config["seed"]<2**32:
        raise ValueError("种子范围为 0 至 2^32-1")
    settings=config["integration"]
    if not (0 < settings["periods"]<=100 and 1e-12<=settings["accuracy"]<=1e-4 and 0<settings["max_time"]<=100):
        raise ValueError("轨道积分设置越界")
    for d in config["branches"]:
        if d["status"]!="ok":
            raise ValueError("计算分支包含无效距离")
        generate_samples(config["target"],d,config["final_rv"],n=2,seed=config["seed"],
                         missing_correlations=config["missing_correlations"])


def collect_raw(config,directory):
    destination=directory/"raw_queries"
    destination.mkdir()
    def visit(value):
        if isinstance(value,dict):
            for key,sub in list(value.items()):
                if key=="raw_file" and isinstance(sub,str) and Path(sub).is_file():
                    src=Path(sub).resolve()
                    if RUNTIME not in src.parents:
                        continue
                    name=src.name
                    shutil.copyfile(src,destination/name)
                    value["run_raw_file"]="raw_queries/"+name
                else:
                    visit(sub)
        elif isinstance(value,list):
            for v in value:
                visit(v)
    visit(config)


def current_job():
    if not LOCK.exists():
        return None
    try:
        lock=read_json(LOCK)
        path=RUNS/lock["run_id"]
        status=read_json(path/"status.json")
        if status["state"] in {"complete","complete_with_errors","failed"}:
            LOCK.unlink(missing_ok=True)
            return None
        pid=status.get("pid") or lock.get("pid")
        if pid:
            try:
                os.kill(int(pid),0)
            except ProcessLookupError:
                write_json(path/"status.json",{**status,"state":"failed","message":"计算进程已退出；保留已有分支与日志"})
                LOCK.unlink(missing_ok=True)
                return None
        return path
    except (OSError,ValueError,KeyError):
        return None


def _create_run_directory(save_name):
    base = save_name.strip()
    if base:
        if base.lower().endswith(".zip"):
            base = base[:-4].rstrip()
        if (
            not base or base.startswith(".") or base.endswith(".") or not base.isprintable()
            or any(char in '/\\:*?"<>|' for char in base) or len(base.encode("utf-8")) > 240
        ):
            raise ValueError("请输入有效的保存文件名，可使用中文和空格，最长 240 字节。")
    else:
        base = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ_") + uuid.uuid4().hex[:10]

    for version in count(1):
        run_id = base if version == 1 else f"{base}-{version}"
        path = RUNS / run_id
        try:
            path.mkdir()
        except FileExistsError:
            continue
        return path


def start_job(config, *, save_name=""):
    from .memory_jobs import active_job
    if active_job():raise ValueError("已有内存计算任务运行中，请等待完成")
    validate_config(config)
    existing=current_job()
    if existing:
        raise ValueError(f"已有任务运行中：{existing.name}；控件刷新不会重复启动")
    fd=os.open(str(LOCK),os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    try:
        path = _create_run_directory(save_name)
        run_id = path.name
        # Snapshot must not mutate Streamlit's nested observation/provenance state.
        config=copy.deepcopy(config)
        config["config_fingerprint"]=fingerprint(config)
        config["run_id"]=run_id
        config["created_at"]=utcnow()
        collect_raw(config,path)
        write_json(path/"config.json",config)
        write_json(path/"status.json",{"state":"queued","fraction":0,"message":"等待独立科学计算进程","run_id":run_id})
        os.write(fd, __import__("json").dumps({"run_id":run_id,"pid":os.getpid()}).encode())
        log=(path/"run.log").open("ab",buffering=0)
        child=subprocess.Popen([sys.executable,"-B","-m","sdw.worker",str(path)],cwd=APP,stdout=log,stderr=subprocess.STDOUT,
                               env=dict(os.environ),start_new_session=True)
        log.close()
        write_json(LOCK,{"run_id":run_id,"pid":child.pid})
        def watch_process():
            code=child.wait()
            try:
                state=read_json(path/"status.json")
                if state["state"] not in {"complete","complete_with_errors","failed"}:
                    write_json(path/"status.json",{**state,"state":"failed","pid":child.pid,
                        "message":f"计算进程退出 (code={code})，未生成完整结果；请查看 run.log", "exit_code":code})
                if LOCK.exists() and read_json(LOCK).get("run_id")==run_id:
                    LOCK.unlink(missing_ok=True)
            except (OSError,ValueError,KeyError):
                pass
        threading.Thread(target=watch_process,name="stellar-worker-"+run_id,daemon=True).start()
    except Exception:
        LOCK.unlink(missing_ok=True)
        raise
    finally:
        os.close(fd)
    return path


def load_run(path):
    path=inside_app(path)
    config=read_json(path/"config.json")
    output={"path":path,"run_id":config.get("run_id") or path.name,"persistent":True,
            "config":config,"status":read_json(path/"status.json"),"samples":{},"inputs":{},"summaries":{},
            "metadata":read_json(path/"metadata.json") if (path/"metadata.json").is_file() else {}}
    for kind in ("samples","inputs"):
        for file in sorted(path.glob(f"*_{kind}_*.parquet")):
            branch=file.stem.split(f"_{kind}_",1)[1]
            if branch in output[kind]:
                raise ValueError(f"保存文件包含重复的 {kind} 距离分支：{branch}")
            frame=pd.read_parquet(file)
            if "sample_id" not in frame or frame["sample_id"].isna().any() or frame["sample_id"].duplicated().any():
                raise ValueError("保存样本缺少非空且唯一的 sample_id")
            if "source_id" in frame and not frame["source_id"].map(lambda x:isinstance(x,str)).all():
                raise ValueError("source ID 类型错误，不能读取为浮点数")
            output[kind][branch]=frame
    for file in sorted(path.glob("*_summary_*.csv")):
        output["summaries"][file.stem.split("_summary_",1)[1]]=normalize_summary(pd.read_csv(file))
    return output


def run_files(path):
    """The same regular run files are listed, downloaded and archived."""
    path=inside_app(path)
    return sorted(file for file in path.rglob("*") if file.is_file() and
                  not file.is_symlink() and not file.name.endswith(".tmp"))


def zip_run(path):
    path=inside_app(path)
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for file in run_files(path):
            z.write(file,str(file.relative_to(path)))
    return buf.getvalue()


def import_run(data):
    name="import_"+uuid.uuid4().hex[:12]
    path=RUNS/name
    allowed={".json",".parquet",".csv",".log",".ini",".html",".png",".svg",".response",".datalink"}
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        entries=z.infolist()
        if sum(x.file_size for x in entries)>500_000_000 or len(entries)>1000:
            raise ValueError("运行包超过 500 MB 或文件数上限")
        for entry in entries:
            p=Path(entry.filename)
            if p.is_absolute() or ".." in p.parts or ((entry.external_attr>>16)&0o170000)==0o120000:
                raise ValueError("运行包含不安全路径或符号链接")
            if not entry.is_dir() and p.suffix not in allowed:
                raise ValueError(f"运行包包含未支持文件 {p.name}")
        if not {"config.json","status.json"} <= {x.filename for x in entries}:
            raise ValueError("运行包缺少 config.json / status.json")
        path.mkdir()
        for entry in entries:
            dest=path/entry.filename
            if entry.is_dir():
                dest.mkdir(parents=True,exist_ok=True)
            else:
                dest.parent.mkdir(parents=True,exist_ok=True)
                dest.write_bytes(z.read(entry))
    load_run(path)
    return path
