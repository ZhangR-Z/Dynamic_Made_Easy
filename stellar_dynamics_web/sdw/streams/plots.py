"""Display-only sky context; search uses all original spherical segments."""
import numpy as np
import plotly.graph_objects as go
from plotly.colors import qualitative
from .catalogue import load_nodes
from .window import HALF_WIDTH_DEG, TAN_LIMIT, tangent_basis
from ..plot_format import scientific_axes


def _continuous_ra(ra, centre):
    return (np.asarray(ra) - centre + 180.) % 360. - 180. + centre


def _ra_ticks(lower, upper):
    """Label unwrapped plotting positions with their original 0–360° RA."""
    if (lower >= 0. and upper < 360.) or upper <= lower:
        return {}
    spacing = (upper - lower) / 8.
    unit = 10. ** np.floor(np.log10(spacing))
    step = next(m * unit for m in (1., 2., 2.5, 5., 10.) if m * unit >= spacing)
    ticks = np.arange(np.ceil(lower / step) * step, upper + step * 1e-9, step)
    return dict(tickmode='array', tickvals=ticks,
                ticktext=[f'{round(float(value), 9) % 360.:.9g}' for value in ticks])


def _icrs_path(points, basis, centre_ra):
    """Undo the gnomonic projection after clipping the tracks on the sphere."""
    vectors = np.column_stack((np.deg2rad(points), np.ones(len(points)))) @ basis.T
    x, y, z = vectors.T
    ra = _continuous_ra(np.rad2deg(np.arctan2(y, x)), centre_ra)
    dec = np.rad2deg(np.arctan2(z, np.hypot(x, y)))
    return np.column_stack((ra, dec))


def _window_bounds(basis, ra, dec):
    # Corners give the RA extremes outside the poles. The meridian crossings
    # also give the declination extremes of the projected window.
    edges = np.array([(x, y) for y in (-TAN_LIMIT, TAN_LIMIT) for x in (-TAN_LIMIT, 0., TAN_LIMIT)])
    lon, lat = _icrs_path(edges, basis, ra).T
    ra_range = [float(lon.min()), float(lon.max())]
    dec_range = [float(lat.min()), float(lat.max())]
    if 90. - abs(dec) <= HALF_WIDTH_DEG:
        ra_range = [ra - 180., ra + 180.]
        if dec > 0.:
            dec_range[1] = 90.
        else:
            dec_range[0] = -90.
    return ra_range, dec_range


def sky_plot(target, detail):
    track = detail['track']
    nodes = load_nodes(track['nodes_file'])
    point = detail['nearest']
    ra = float(target['ra']) % 360.
    nearest_ra = float(_continuous_ra(point['ra'], ra))
    xy = np.column_stack((_continuous_ra(nodes['ra'], ra), nodes['dec']))
    xy[~nodes['valid_sky']] = np.nan
    gaps = nodes['break_before'][1:] | (np.abs(np.diff(xy[:, 0])) > 180.)
    xy = np.insert(xy, np.flatnonzero(gaps) + 1, [np.nan, np.nan], axis=0)
    hover = 'RA %{customdata:.5f}° · Dec %{y:+.5f}°<extra>%{fullData.name}</extra>'
    fig = go.Figure(go.Scattergl(x=xy[:, 0], y=xy[:, 1], mode='lines', name=track['track_id'],
                                customdata=xy[:, 0] % 360., hovertemplate=hover))
    fig.add_trace(go.Scatter(x=[ra], y=[target['dec']], mode='markers', name='目标星',
                             customdata=[ra], hovertemplate=hover, marker=dict(size=10, color='#d74f42')))
    fig.add_trace(go.Scatter(x=[nearest_ra], y=[point['dec']], mode='markers', name='最近连续轨迹位置',
                             customdata=[point['ra']], hovertemplate=hover, marker=dict(size=9, color='#2b9676')))
    shown_ra = np.r_[ra, nearest_ra, xy[:, 0]]
    fig.update_xaxes(title='ICRS RA [deg]', **_ra_ticks(np.nanmin(shown_ra), np.nanmax(shown_ra)))
    fig.update_layout(title=track['track_id'], yaxis_title='ICRS Dec [deg]', height=450)
    return scientific_axes(fig)


def window_figure(target, tracks, focus):
    """Draw the visible literature tracks; focus is the one angular offset to mark."""
    fig = go.Figure()
    ra = float(target['ra']) % 360.
    dec = float(target['dec'])
    basis = tangent_basis(ra, dec)
    ra_range, dec_range = _window_bounds(basis, ra, dec)
    ra_span = ra_range[1] - ra_range[0]
    dec_span = dec_range[1] - dec_range[0]
    palette = qualitative.Dark24
    colors = {name: palette[i % len(palette)]
              for i, name in enumerate(sorted({t['stream_id'] for t in tracks}))}
    anchors = {}
    for track in tracks:
        name, tid = track['stream_id'], track['track_id']
        angle = track['nearest']['angular_offset_deg']
        hover = (f'{name} · {tid}<br>距目标最近 {angle:.3f}°'
                 '<br>RA %{customdata:.5f}° · Dec %{y:+.5f}°<extra></extra>')
        paths = []
        for projected in track['paths']:
            # Sample long segments before changing projections so they can bend in RA/Dec.
            lengths = np.linalg.norm(np.diff(projected, axis=0), axis=1)
            if lengths.max(initial=0.) > .25:
                along = np.r_[0., np.cumsum(lengths)]
                samples = np.union1d(along, np.arange(.25, along[-1], .25))
                projected = np.column_stack([np.interp(samples, along, axis) for axis in projected.T])
            path = _icrs_path(projected, basis, ra)
            paths.extend(np.split(path, np.flatnonzero(np.abs(np.diff(path[:, 0])) > 180.) + 1))
            point = path[np.argmin(path[:, 0])]  # right-hand side on an east-left sky map
            if name not in anchors or point[0] < anchors[name][0]:
                anchors[name] = point
        lines = [np.vstack((p, [np.nan, np.nan])) for p in paths if len(p) > 1]
        if lines:
            xy = np.concatenate(lines)
            fig.add_scatter(x=xy[:, 0], y=xy[:, 1], mode='lines', name=tid, hovertemplate=hover,
                            customdata=xy[:, 0] % 360.,
                            connectgaps=False, line=dict(color=colors[name], width=2,
                                                         dash='solid' if track['default_on'] else 'dash'))
        points = [p[0] for p in paths if len(p) == 1]
        if points:
            xy = np.asarray(points)
            fig.add_scatter(x=xy[:, 0], y=xy[:, 1], mode='markers', name=tid, customdata=xy[:, 0] % 360.,
                            hovertemplate=hover, marker=dict(color=colors[name], size=5))

    # One labelled leader per catalogue name, even if several papers cover the field.
    ordered = sorted(anchors, key=lambda n: anchors[n][1])
    for i, name in enumerate(ordered):
        x, y = anchors[name]
        label_y = y if len(ordered) == 1 else dec_range[0] + dec_span * (i + .5) / len(ordered)
        fig.add_annotation(text=name, x=x, y=y, xref='x', yref='y', axref='x', ayref='y',
                           ax=ra_range[0] - .025 * ra_span, ay=label_y, xanchor='left', arrowhead=0,
                           arrowwidth=1, arrowcolor='#a0a8ae', font=dict(color=colors[name]))

    if focus is not None:
        point = focus['nearest']
        xy = focus['nearest_xy']
        angle = point['angular_offset_deg']
        if np.max(np.abs(xy)) <= TAN_LIMIT + 1e-9:
            nearest_ra = float(_continuous_ra(point['ra'], ra))
            nearest_dec = point['dec']
            fig.add_scatter(x=[ra, nearest_ra], y=[dec, nearest_dec], mode='lines+markers', name='最近位置',
                            line=dict(dash='dot', color='#4c5664', width=2),
                            marker=dict(symbol='circle-open', color='#263347', size=[0, 12]),
                            hovertemplate=(f"{focus['track_id']} · 最近角距 {angle:.3f}°"
                                           f"<br>RA {point['ra']:.5f}° · Dec {point['dec']:+.5f}°<extra></extra>"))
            fig.add_annotation(x=(ra + nearest_ra) / 2., y=(dec + nearest_dec) / 2., text=f'{angle:.3f}°', yshift=13,
                               showarrow=False, bgcolor='rgba(255,255,255,0.9)', font_color='#263347')
        else:
            fig.add_annotation(x=0.02, y=0.98, xref='paper', yref='paper', showarrow=False,
                               text=f'{focus["track_id"]} 最近点在图外 · {angle:.3f}°')

    fig.add_scatter(x=[ra], y=[dec], name='目标星', mode='markers',
                    marker=dict(symbol='star', color='#bf352e', size=16, line=dict(color='white', width=1)),
                    hovertemplate=(f"Gaia {target.get('release', '')} {target.get('source_id', '')}"
                                   f"<br>RA {target['ra']:.5f}° · Dec {target['dec']:+.5f}°<extra></extra>"))
    fig.update_xaxes(title='ICRS RA [deg]', range=ra_range[::-1], constrain='domain', zeroline=False,
                     **_ra_ticks(*ra_range))
    fig.update_yaxes(title='ICRS Dec [deg]', range=dec_range, constrain='domain', zeroline=False,
                     scaleanchor='x', scaleratio=ra_span / dec_span)
    fig.update_layout(height=max(460, 110 + 23 * len(ordered)), template='plotly_white',
                      margin=dict(l=58, r=135, t=15, b=58), hovermode='closest', showlegend=False,
                      uirevision=f"{target['ra']}|{target['dec']}")
    return fig
