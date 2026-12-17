"""Process entry point with a private anonymous connection, no result directory."""
from .paths import APP
from multiprocessing.connection import Connection
import sys
import traceback


def main():
    connection=Connection(int(sys.argv[1]))
    try:
        request=connection.recv()
        def progress(status):connection.send(("progress",status))
        if request["kind"]=="mc":
            from .memory_calculation import calculate
            result=calculate(request["payload"],request["run_id"],progress)
        elif request["kind"]=="association":
            from .substructure.memory import calculate_association
            p=request["payload"]
            result=calculate_association(p["base"],p["chemistry"],p["reference_cache"],request["run_id"],progress)
        else:raise ValueError("未知内存计算任务")
        connection.send(("result",result))
    except Exception as exc:
        connection.send(("error",dict(message=f"{type(exc).__name__}: {exc}",traceback=traceback.format_exc())))
    finally:connection.close()


if __name__=="__main__":main()
