"""Single-user background job guard, independent of the main MC task."""
import os
import sys
import uuid
import subprocess
import threading
from pathlib import Path
import pandas as pd
from ..paths import APP,RUNTIME,inside_app
from ..common import write_json,read_json,utcnow,fingerprint
from .reference_frame import reference_profile,observation_frame,observation_digest,sha256_file
from .cache import feature_key,evaluation_key,save_presentation
from ..solar import selected_vlsr

LOCK=RUNTIME/"active_substructure_job.json"
TERMINAL={"complete","complete_with_errors","failed"}


def current_job():
    if not LOCK.is_file():return None
    lock=read_json(LOCK);path=inside_app(lock["path"])
    state=read_json(path/"status.json")
    if state["state"] in TERMINAL:
        LOCK.unlink(missing_ok=True);return None
    try:os.kill(int(lock["pid"]),0)
    except ProcessLookupError:
        write_json(path/"status.json",dict(**{k:v for k,v in state.items() if k not in {"state","message"}},state="failed",message="参考计算进程已退出；查看 association.log"))
        LOCK.unlink(missing_ok=True);return None
    return path


def prepare_request(run_path,chemistry=None):
    path=inside_app(run_path);config=read_json(path/"config.json");profile=reference_profile()
    root=path/"substructure";root.mkdir(exist_ok=True)
    chemistry=dict(chemistry or {});branches=[];features={}
    for file in sorted(path.glob("*_samples_*.parquet")):
        branch=file.stem.split("_samples_",1)[1]
        obs,_=observation_frame(pd.read_parquet(file),config.get("n_samples"));digest=observation_digest(obs)
        context=dict(run_id=path.name,distance_source=branch,rv_rule=fingerprint(config.get("final_rv")),mc_seed=config.get("seed"))
        key=feature_key(digest,profile,context);features[branch]=key
        branches.append(dict(branch=branch,file=str(file),sha256=sha256_file(file),observation_sha256=digest,context=context,feature_key=key))
    if not branches:raise ValueError("请先加载含逐次观测输入的完整 MC 结果")
    vlsr = selected_vlsr(profile)
    key=evaluation_key(features,chemistry,vlsr=vlsr);out=root/"evaluations"/key
    if out.exists() and (not (out/"status.json").exists() or read_json(out/"status.json")["state"] not in {"complete","complete_with_errors"}):
        # A retry appends a directory; completed retries are reusable too.
        retries=[p for p in out.parent.glob(key+"_retry_*") if (p/"status.json").exists() and
                 read_json(p/"status.json")["state"] in {"complete","complete_with_errors"}]
        out=max(retries,key=lambda p:p.stat().st_mtime) if retries else out.with_name(key+"_retry_"+uuid.uuid4().hex[:8])
    return dict(run_path=str(path),config_sha256=sha256_file(path/"config.json"),reference_profile=profile,
        branches=branches,chemistry=chemistry,toomre_vlsr_kms=vlsr,
        evaluation_key=key,evaluation_path=str(out),submitted_at=utcnow())


def start_association(run_path,chemistry=None):
    from ..memory_jobs import active_job
    if active_job():raise ValueError("已有内存计算任务运行中，请等待完成")
    from ..storage import current_job as main_job
    if main_job():raise ValueError("主 MC 正在计算，请完成后再启动子结构参考计算")
    active=current_job()
    if active:raise ValueError("已有子结构任务运行中；控件刷新不会重复启动")
    req=prepare_request(run_path,chemistry);out=Path(req["evaluation_path"])
    save_presentation(out.parent.parent)
    if (out/"status.json").exists() and read_json(out/"status.json")["state"] in {"complete","complete_with_errors"}:
        return dict(cached=True,evaluation_path=str(out),request_path=None)
    fd=os.open(LOCK,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    request=out.parent.parent/"requests"/uuid.uuid4().hex
    try:
        request.mkdir(parents=True)
        write_json(request/"request.json",req)
        write_json(request/"status.json",dict(state="queued",message="等待独立参考计算进程",fraction=0,evaluation_path=str(out)))
        os.write(fd,__import__("json").dumps(dict(path=str(request),pid=os.getpid())).encode())
        with (request/"association.log").open("ab",buffering=0) as log:
            child=subprocess.Popen([sys.executable,"-B","-m","sdw.substructure.worker",str(request)],cwd=APP,
                stdout=log,stderr=subprocess.STDOUT,env=dict(os.environ),start_new_session=True)
        write_json(LOCK,dict(path=str(request),pid=child.pid))
        def watch():
            code=child.wait()
            try:
                status=read_json(request/"status.json")
                if status["state"] not in TERMINAL:
                    write_json(request/"status.json",dict(state="failed",message=f"参考进程退出，code={code}；查看 association.log",fraction=status.get("fraction",0),evaluation_path=str(out)))
                if LOCK.is_file() and read_json(LOCK).get("path")==str(request):LOCK.unlink(missing_ok=True)
            except (OSError,ValueError,KeyError):pass
        threading.Thread(target=watch,name="substructure-worker",daemon=True).start()
    except Exception:
        LOCK.unlink(missing_ok=True);raise
    finally:os.close(fd)
    return dict(cached=False,evaluation_path=str(out),request_path=str(request))
