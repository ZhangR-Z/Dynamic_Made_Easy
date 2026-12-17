"""Run from any working directory; all writable state stays in this directory."""
from sdw.paths import APP, RUNTIME
import os
import sys


def main():
    os.chdir(APP)
    import streamlit.file_util as file_util
    # Streamlit 1.41 otherwise stores credentials/secrets below ~/.streamlit.
    # Redirect its API (also used by bootstrap) without changing HOME.
    file_util.get_streamlit_file_path=lambda *parts: str(RUNTIME.joinpath("streamlit",*parts))
    (RUNTIME/"streamlit").mkdir(exist_ok=True)
    from streamlit.web import cli
    sys.argv=["streamlit","run",str(APP/"app.py"),"--server.address=127.0.0.1", "--server.port=8501",
              "--server.headless=true","--browser.gatherUsageStats=false","--server.fileWatcherType=auto",
              "--server.runOnSave=true","--client.toolbarMode=minimal",*sys.argv[1:]]
    raise SystemExit(cli.main())


if __name__=="__main__":
    main()
