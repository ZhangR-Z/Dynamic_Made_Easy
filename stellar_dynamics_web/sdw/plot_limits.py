"""Display-only limits for an existing MC figure; never filter its samples."""
import math

RANGE_INPUT_KEYS=("plot_axis_xmin","plot_axis_xmax","plot_axis_ymin","plot_axis_ymax")


def _bound(value,label):
    if value is None or isinstance(value,str) and not value.strip():
        return None
    try:
        value=float(value)
    except (ValueError,TypeError,OverflowError):
        raise ValueError(f"{label}必须是数字，可使用科学计数法；留空表示自动。") from None
    if not math.isfinite(value):
        raise ValueError(f"{label}必须是有限数字，不能使用 NaN 或无穷大。")
    return value


def apply_axis_ranges(fig,xmin=None,xmax=None,ymin=None,ymax=None):
    meta=dict(fig.layout.meta or {})
    defaults=meta.get("default_axis_ranges",{})
    limits={}
    for axis,lower,upper in (("x",xmin,xmax),("y",ymin,ymax)):
        low=_bound(lower,axis.upper()+" 轴最小值")
        high=_bound(upper,axis.upper()+" 轴最大值")
        if low is not None and high is not None and low>=high:
            raise ValueError(f"{axis.upper()} 轴最小值必须小于最大值；当前图形范围未改变。")
        if low is None and high is None:
            low,high=defaults.get(axis,(None,None))
        limits[axis]=[low,high]
    # Validate both axes before mutating either, so a bad draft is atomic.
    for axis,(low,high) in limits.items():
        options=dict(range=None,autorange=True) if low is None and high is None else dict(
            range=[low,high],autorange="min" if low is None else "max" if high is None else False)
        getattr(fig,"update_"+axis+"axes")(**options)
    revision=meta.get("axis_range_revision",0)+1
    meta.update(axis_ranges=limits,axis_range_revision=revision)
    # A repeated Apply must also override zoom/pan performed in the browser.
    fig.update_layout(meta=meta,uirevision="axis_ranges_"+str(revision))
    return fig


def axis_ranges(fig):
    return {axis:list(getattr(fig.layout,axis+"axis").range or (None,None)) for axis in ("x","y")}
