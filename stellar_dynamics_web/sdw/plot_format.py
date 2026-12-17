"""Display-only scientific notation; never rescale the plotted values."""
import math

LARGE_NUMBER=10000.


def number_text(value,precision=6):
    """Plain/scientific text without SI suffixes, including negative magnitudes."""
    if value is None:return ""
    try:number=float(value)
    except (ValueError,TypeError):return str(value)
    if not math.isfinite(number):return str(value)
    if precision is None:
        # Hover metadata should retain the precision of the original value.
        if abs(number)>LARGE_NUMBER:
            from decimal import Decimal
            return format(Decimal(str(value)).normalize(),"e")
        return str(value)
    if abs(number)>LARGE_NUMBER:
        mantissa,exponent=f"{number:.{precision-1}e}".split("e")
        return mantissa.rstrip("0").rstrip(".")+"e"+f"{int(exponent):+d}"
    return f"{number:.{precision}g}"


def scientific_axes(figure):
    """Let Plotly choose adaptive precision/ticks, using e rather than k/M/B.

    Explicit numeric tickformat overrides exponentformat, so numeric RV time
    axes must use automatic tickformat. Date axes retain their calendar format.
    """
    def apply(axis):
        if axis.type not in {"date","category","multicategory"}:
            axis.update(exponentformat="e",showexponent="all",separatethousands=False)
    figure.for_each_xaxis(apply)
    figure.for_each_yaxis(apply)
    return figure


def static_scientific_axes(axes):
    """PNG: scientific common factors, adaptive precision, no additive offset."""
    from matplotlib.ticker import ScalarFormatter
    for axis in (axes.xaxis,axes.yaxis):
        formatter=ScalarFormatter(useOffset=False,useMathText=True)
        formatter.set_powerlimits((-4,4))
        axis.set_major_formatter(formatter)
