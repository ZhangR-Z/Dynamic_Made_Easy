"""Load exactly the existing potential definition without writing an INI copy."""
from .paths import APP  # Set library cache/config locations before Agama imports.
import hashlib
import numpy as np
import agama
from .potentials import MODELS, parse_custom, check_potential, preset_path


def load_readonly_potential(spec):
    text=spec["ini_text"]
    if hashlib.sha256(text.encode()).hexdigest()!=spec["sha256"]:
        raise ValueError("引力势配置摘要不一致")
    agama.setUnits(length=1,velocity=1,mass=1)
    agama.setNumThreads(1)
    if spec["name"]=="自定义":
        pot=agama.Potential(*[agama.Potential(**c) for c in parse_custom(text)])
    else:
        name=spec["name"]
        if name not in MODELS:raise ValueError("没有可核实的本地势模型："+name)
        original=preset_path(name)
        # Same native Agama INI factory as the saved worker. Do not separately
        # rebuild its density components or silently replace a frozen model.
        if original.read_text()!=text:
            raise ValueError("本地引力势文件在提交后发生变化，请重新选择势模型再计算")
        pot=agama.Potential(str(original))
    check_potential(pot)
    finder=agama.ActionFinder(pot)
    force=np.asarray(pot.force([-8.,0,.03]))
    vc=np.sqrt(max(0.,8.*force[0]))
    probe=np.asarray(finder([-8.,0,.03,0.,.8*vc,.01*vc]))
    if probe.shape!=(3,) or not np.isfinite(probe).all():
        raise ValueError("该势的动作量探针失败；拒绝静默改用其他势")
    return pot,finder
