"""Anonymous IPC jobs: config, progress, errors and frames never use local files."""
from .paths import APP
from copy import deepcopy
from collections import deque
from multiprocessing.connection import Connection
import socket
import subprocess
import sys
import os
import threading
import weakref
import uuid

TERMINAL={"complete","complete_with_errors","failed"}
_LOCK=threading.RLock()
_ACTIVE=None


class MemoryJob:
    def __init__(self,kind,job_id,process,connection):
        self.kind=kind;self.job_id=job_id;self.process=process;self.connection=connection
        self.result=None;self.logs=deque(maxlen=400);self.lock=threading.Lock()
        self._status=dict(state="queued",fraction=0,message="等待内存计算进程",run_id=job_id)

    def status(self):
        with self.lock:return dict(self._status)

    def log_text(self):
        with self.lock:return "".join(self.logs)[-16000:]

    def _read_log(self,stream):
        try:
            for line in iter(stream.readline,""):
                with self.lock:self.logs.append(line)
        finally:stream.close()

    def _watch(self,payload):
        try:
            self.connection.send(dict(kind=self.kind,run_id=self.job_id,payload=payload))
            while True:
                event,data=self.connection.recv()
                with self.lock:
                    if event=="progress":
                        self._status=dict(data)
                        self.logs.append(data.get("message","")+"\n")
                    elif event=="result":
                        data["log"]="".join(self.logs)[-16000:]
                        self.result=data;self._status=dict(data["status"])
                    elif event=="error":
                        self.logs.append(data.get("traceback",""))
                        self._status=dict(state="failed",fraction=0,message=data["message"],run_id=self.job_id)
        except EOFError:pass
        except Exception as exc:
            with self.lock:self._status=dict(state="failed",fraction=0,message=f"内存进程通信失败：{exc}",run_id=self.job_id)
        finally:
            self.connection.close();code=self.process.wait()
            with self.lock:
                if self._status["state"] not in TERMINAL:
                    self._status=dict(state="failed",fraction=self._status.get("fraction",0),message=f"内存计算进程退出 (code={code})",run_id=self.job_id)


def active_job():
    with _LOCK:
        job=_ACTIVE() if _ACTIVE else None
        return job if job and job.status()["state"] not in TERMINAL else None


def start(kind,payload):
    global _ACTIVE
    from .storage import current_job
    from .substructure.jobs import current_job as reference_job
    with _LOCK:
        if active_job() or current_job() or reference_job():raise ValueError("已有计算任务运行中，请等待完成")
        job_id="session_"+uuid.uuid4().hex[:16]
        parent,child=socket.socketpair()
        try:
            process=subprocess.Popen([sys.executable,"-B","-m","sdw.memory_worker",str(child.fileno())],cwd=APP,
                pass_fds=(child.fileno(),),stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                text=True,bufsize=1,env=dict(os.environ),start_new_session=True)
        except Exception:
            parent.close();child.close();raise
        child.close()
        job=MemoryJob(kind,job_id,process,Connection(parent.detach()))
        _ACTIVE=weakref.ref(job)
        for stream in (process.stdout,process.stderr):
            threading.Thread(target=job._read_log,args=(stream,),daemon=True,name="memory-log-"+job_id).start()
        threading.Thread(target=job._watch,args=(payload,),daemon=True,name="memory-worker-"+job_id).start()
        return job


def start_mc(config):
    from .storage import validate_config
    validate_config(config)
    return start("mc",deepcopy(config))


def start_association(result,chemistry):
    # DataFrames are never mutated by plots. Pipe serialization keeps the child
    # independent; no second astrometric sampling takes place.
    return start("association",dict(base={k:result[k] for k in ("config","metadata","samples","inputs","run_id") if k in result},
        chemistry=deepcopy(chemistry),reference_cache=result.get("reference_cache",{})))
