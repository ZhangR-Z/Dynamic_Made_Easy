"""Parameter summary for the collapsed model controls."""

from html import escape


def _summary_field(label, value, unit=None):
    unit_markup = f' <span class="model-summary-unit">{unit}</span>' if unit else ""
    return f"<div><dt>{label}</dt><dd>{escape(value)}{unit_markup}</dd></div>"


def model_summary(name, potential, solar):
    model_name = name if potential else f"{name}（配置无效）"
    position = [_summary_field("引力势", model_name)]
    if solar is None:
        velocity = [_summary_field("太阳参数", "无效")]
    else:
        position.extend([
            _summary_field("R₀", f"{solar['R0']:.12g}", "kpc"),
            _summary_field("z₀", f"{solar['z0']:.12g}", "kpc"),
        ])
        peculiar = solar["velocity_mode"] == "peculiar"
        values = solar["peculiar_velocity_kms"] if peculiar else solar["velocity_xyz_kms"]
        label = "太阳本动" if peculiar else "银心总速度"
        uvw = ", ".join(f"{value:.12g}" for value in values)
        velocity = [_summary_field(f"{label} (U, V, W)", f"({uvw})", "km/s")]
        if peculiar:
            velocity.append(_summary_field("<i>V</i><sub>LSR</sub>", f"{solar['vlsr']:.12g}", "km/s"))

    return (
        '<div class="model-summary-card">'
        f'<dl class="model-summary-fields">{"".join(position)}</dl>'
        f'<dl class="model-summary-fields">{"".join(velocity)}</dl>'
        '</div>'
    )
