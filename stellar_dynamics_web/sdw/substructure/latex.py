"""Typeset the expression tree used by the substructure evaluator."""
_RELATIONS = {"lt": "<", "gt": ">", "le": r"\le", "ge": r"\ge"}
_SYMBOLS = {
    "E": "E",
    "E5": r"\frac{E}{10^5}",
    "ecc": "e",
    "eta": r"\eta",
    "Lz": "L_z",
    "abs_Lz": r"\lvert L_z\rvert",
    "L_perp": r"L_\perp",
    "Lz_limberg": r"L_z^{\mathrm{Limberg}}",
    "Ly_limberg": r"L_y^{\mathrm{Limberg}}",
    "inclination_limberg": r"i^{\mathrm{Limberg}}",
    "Jr": "J_r",
    "Jz": "J_z",
    "Jphi": r"J_{\phi}",
    "jphi": r"J_{\phi}",
    "abs_jphi": r"\lvert J_{\phi}\rvert",
    "action_ratio": r"\frac{J_z-J_r}{J_r+\lvert J_{\phi}\rvert+J_z}",
    "r_apo": r"r_{\mathrm{apo}}",
    "r_peri": r"r_{\mathrm{peri}}",
    "abs_z": r"\lvert z\rvert",
    "z_max": r"z_{\max}",
    "abs_B_sgr": r"\lvert B_{\mathrm{Sgr}}\rvert",
    "FeH": r"[\mathrm{Fe/H}]",
    "AlFe": r"[\mathrm{Al/Fe}]",
    "MgMn": r"[\mathrm{Mg/Mn}]",
    "v_phi_zhang2024": r"v_\phi^{\mathrm{Zhang\,2024}}",
    "vphi": r"v_\phi",
    "abs_vphi": r"\lvert v_\phi\rvert",
    "v_lsr_zhang2024": r"\sqrt{v_x^2+(v_y-V_{\mathrm{LSR}})^2+v_z^2}",
}


def _symbol(field):
    return _SYMBOLS.get(field, r"\mathrm{" + field.replace("_", r"\_") + "}")


def _number(value):
    return f"{value:,}".replace(",", r"\,")


def latex_expression(node):
    op = node["op"]
    if op == "and":
        rows = (latex_expression(child) for child in node["args"])
        return r"\left\{\begin{aligned} & " + r" \\ & ".join(rows) + r"\end{aligned}\right."
    if op == "or":
        branches = (latex_expression(child) for child in node["args"])
        return r"\left[ " + r"\;\lor\;".join(branches) + r" \right]"
    if op == "polygon":
        points = [rf"({_number(x)},\,{_number(y)})" for x, y in node["vertices"]]
        rows = [r",\; ".join(points[i:i+2]) for i in range(0, len(points), 2)]
        point = rf"\left({_symbol(node['x'])},\,{_symbol(node['y'])}\right)"
        polygon = r"\operatorname{Polygon}\left[\begin{gathered}" + r", \\ ".join(rows) + r"\end{gathered}\right]"
        return point + r"\in " + polygon

    field = _symbol(node["field"])
    if op == "between":
        return f"{_number(node['lo'])} < {field} < {_number(node['hi'])}"
    if op == "linear_ge":
        intercept = node["intercept"]
        sign = "+" if intercept >= 0 else "-"
        return rf"{field} \ge {_number(node['slope'])}\,{_symbol(node['other'])} {sign} {_number(abs(intercept))}"
    return f"{field} {_RELATIONS[op]} {_number(node['value'])}"
