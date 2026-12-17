"""Explicit, cached literature membership and three-sigma comparison panels.

No catalogue query or scientific calculation is performed by display controls.
DTG and stream results use the same presentation contract; an empty stream
registry is shown as unconnected rather than as an implemented science model.
"""
from __future__ import annotations

import json

import pandas as pd
import streamlit as st

from ..common import clean
from ..ui_helpers import error_message
from .engine import WARNING_TEXT as WARNING


STATUS_LABELS = {
    "complete": "完整评估", "partial": "部分样本未确定", "unresolved": "未确定",
    "prefiltered": "预筛不相交", "prefiltered_no_overlap": "预筛不相交",
    "not_comparable": "参考条件未对齐", "profile_mismatch": "参考条件未对齐",
    "profile_not_comparable": "参考条件未对齐",
    "invalid_model": "参考范围不可用", "missing_fields": "缺少比较字段",
    "invalid_reference_model": "参考范围不可用", "missing_comparison_fields": "缺少比较字段",
    "unsupported_profile": "参考条件尚未接入", "unverified_profile": "参考条件尚未核实",
}
MEMBER_STATUS_LABELS = {
    "coordinate_candidates":"坐标身份候选；请核对历元、原始标识与歧义",
    "candidate_identity_matches": "候选身份关联命中（名称／别名补链）",
    "matched": "文献身份记录命中；成员状态见原文", "success": "查询完成", "complete": "查询完成",
    "matched_partial_coverage": "文献身份记录命中；部分跨版本目录未完成查询",
    "no_match": "当前收录成员表未发现", "not_found": "当前收录成员表未发现",
    "not_in_collected_tables": "当前收录成员表未发现",
    "ambiguous": "身份关联有歧义", "identity_ambiguous": "身份关联有歧义",
    "identity_unresolved": "身份关联未确定", "request_failed": "跨版本关联请求失败",
    "unsupported_release": "当前发布版本暂不支持身份关联",
}


def clear_association_view(state):
    """Clear only the new literature panel state, not the existing criteria UI."""
    for key in list(state):
        if str(key).startswith("_literature_"):
            state.pop(key, None)


def _frame(value):
    if isinstance(value, pd.DataFrame):
        return value
    return pd.DataFrame(value or [])


def _text(value):
    if isinstance(value, (list, tuple)):
        return ", ".join(str(v) for v in value)
    if value is None:
        return ""
    if isinstance(value, (str, dict)):
        return str(value)
    try:
        return "" if pd.isna(value) else str(value)
    except (TypeError, ValueError):
        return str(value)


def _pick(row, *names, default=""):
    for name in names:
        value = row.get(name)
        if _text(value):
            return value
    return default


def _kind_frame(frame, kind):
    if frame.empty:
        return frame
    if "kind" not in frame:
        return frame if kind == "dtg" else frame.iloc[:0]
    return frame.loc[frame["kind"].eq(kind)]


def _links(frame):
    return {name: st.column_config.LinkColumn(name, display_text="打开")
            for name in ("原文", "原始星表") if name in frame}


def membership_view(frame):
    """Small user-facing table; preserve original identifiers in raw downloads."""
    tracks={}
    if 'kind' in frame and frame.kind.eq('stream').any():
        from ..streams.catalogue import load_catalogue
        for track in load_catalogue()['tracks']:
            tracks.setdefault(track['stream_id'],[]).append(track['track_id'])
    rows = []
    for row in frame.to_dict("records"):
        group_name = _text(_pick(row, "display_name", "original_group_id", "group_name", "group_key"))
        if _text(row.get("catalogue_id")) == "Dodd2023" and group_name.isdecimal():
            level = {"algorithm_cluster": "Cluster", "higher_level_group": "Group"}.get(row.get("group_level"))
            if level:
                group_name = f"{level} {group_name}"
        rows.append({
            "文献": _text(_pick(row, "short_reference", "reference", "catalogue_id", "paper_id")),
            "文献分组": group_name,
            "substructure": _text(row.get("substructure")),
            "收录性质": _text(row.get("membership_role")),
            "成员状态": "论文分析剔除" if _text(row.get("status")) == "excluded_by_author" else _text(row.get("membership_status")),
            "原文概率": _pick(row,"membership_probability",default=None),
            "原始标记": _text(row.get("raw_membership")),
            "名称关联": _text(row.get("name_link_status")),
            "版本关系": _text(row.get("literature_versions")),
            "匹配角距 [arcsec]": _pick(row,"match_distance_arcsec",default=None),
            "分组方案": _text(_pick(row, "grouping_version", "version")),
            "身份匹配": _text(_pick(row, "identity_display", "identity_match_method", "match_method", "identity_method")),
            "原文": _text(_pick(row, "reference_url", "paper_url")),
            "原始星表": _text(row.get("source_url")),
        })
        if tracks:
            name=_text(_pick(row,'canonical_stream','display_name'))
            rows[-1]['galstreams轨迹']='; '.join(tracks.get(name,[])) if row.get('kind')=='stream' else ''
    return pd.DataFrame(rows)


def _fraction(row):
    value = _pick(row, "fraction", "compatibility_fraction", "compatibility", default=None)
    if value is not None:
        return f"{100 * float(value):.2f}%"
    lo = _pick(row, "fraction_lower_bound", default=None)
    hi = _pick(row, "fraction_upper_bound", default=None)
    if lo is not None and hi is not None:
        return f"未完整确定（{100 * float(lo):.2f}–{100 * float(hi):.2f}%）"
    return "未评估"


def compatibility_view(frame):
    rows = []
    for row in frame.to_dict("records"):
        rows.append({
            "文献分组": _text(_pick(row, "display_name", "original_group_id", "group_name", "group_key")),
            "3σ 相容度": _fraction(row),
            "substructure": _text(row.get("substructure")),
            "文献": _text(_pick(row, "short_reference", "reference", "catalogue_id", "paper_id")),
            "比较参数": _text(_pick(row, "fields", "comparison_fields")),
            "参考成员数": _pick(row, "n_reference", "reference_n", "n_members", default=None),
            "MC 命中": _pick(row, "N_hit", "n_hit", default=None),
            "MC 总数": _pick(row, "N_requested", "n_requested", "N_total", default=None),
            "MC 未确定": _pick(row, "N_unresolved", "n_unresolved", default=None),
            "距离来源": _text(_pick(row, "distance_source", "branch")),
            "状态": STATUS_LABELS.get(_text(row.get("status")), _text(row.get("status"))),
            "原因": _text(_pick(row, "reason", "notes", "reason_counts")),
            "原文": _text(_pick(row, "reference_url", "paper_url")),
        })
    return pd.DataFrame(rows)


def _notes(notes):
    if isinstance(notes, str):
        notes = [notes]
    translations = {
        "No stellar-stream member catalogue has been registered yet; track nodes are excluded.": "星流成员目录尚未接入；后续将与 DTG 同时检索。",
        "Exact-ID misses do not establish non-membership.": "成员表未命中不代表非成员。",
        "Reference profiles must be checked before scoring; all model centres alone are not sufficient.": "只有参考条件已核实的团块才计算相容度；各目录的覆盖范围见下表。",
    }
    for note in notes or []:
        st.caption(translations.get(str(note), str(note)))


def box_projection(features, flags, model, x, y, max_points=5000):
    """Draw existing reference-coordinate rows and their complete box states."""
    import numpy as np
    import plotly.graph_objects as go
    from ..plot_format import scientific_axes

    if x == y or x not in model["fields"] or y not in model["fields"]:
        raise ValueError("请选择参考模型中两个不同的比较参数")
    uid = model.get("group_uid", model["group_key"])
    frame = features[["sample_id", x, y]].copy()
    if frame.sample_id.duplicated().any():
        raise ValueError("参考样本的 sample_id 不唯一")
    if flags is not None and uid in flags:
        if flags.sample_id.duplicated().any() or set(frame.sample_id) != set(flags.sample_id):
            raise ValueError("绘图样本与完整判据标记 sample_id 不一致")
        frame = frame.merge(flags[["sample_id", uid]], on="sample_id", how="left", sort=False, validate="one_to_one")
    else:
        frame[uid] = -1
    finite = np.isfinite(frame[[x, y]].to_numpy(dtype=float)).all(axis=1)
    visible = frame.loc[finite]
    n_finite = len(visible)
    if len(visible) > max_points:
        visible = visible.iloc[np.linspace(0, len(visible) - 1, max_points, dtype=int)]
    factor = lambda field: 100000. if field == "E" else 1.
    units = model.get("units", {})
    label = lambda field: field + " [" + ("10^5 (km/s)^2" if field == "E" else units.get(field, "1")) + "]"
    figure = go.Figure()
    for state, name, color in [(0, "不满足完整3σ框", "#b8bdc7"), (-1, "完整判据未确定", "#d98c10"), (1, "满足完整3σ框", "#00876c")]:
        part = visible[visible[uid].eq(state)]
        if len(part):
            figure.add_trace(go.Scattergl(
                x=part[x].to_numpy(dtype=float) / factor(x), y=part[y].to_numpy(dtype=float) / factor(y),
                mode="markers", name=name, marker=dict(size=4, color=color, opacity=.65),
                customdata=part.sample_id.map(str).to_numpy()[:, None],
                hovertemplate="sample_id=%{customdata[0]}<br>" + label(x) + "=%{x}<br>" + label(y) + "=%{y}<extra>%{fullData.name}</extra>",
            ))
    center, scales = model["center"], model.get("scales", model.get("scale"))
    boundaries = {}
    for field in (x, y):
        mean, sigma = float(center[field]), float(scales[field])
        if not np.isfinite([mean, sigma]).all() or sigma <= 0:
            raise ValueError("模型的中心值或散布不可用于3σ框绘图")
        boundaries[field] = ((mean - 3 * sigma) / factor(field), (mean + 3 * sigma) / factor(field))
    figure.add_shape(type="rect", x0=boundaries[x][0], x1=boundaries[x][1],
                     y0=boundaries[y][0], y1=boundaries[y][1], line=dict(color="#263238", width=2),
                     fillcolor="rgba(0,0,0,0)")
    figure.add_trace(go.Scatter(x=[float(center[x]) / factor(x)], y=[float(center[y]) / factor(y)],
                               mode="markers", name="参考中心", marker=dict(symbol="x", color="#263238", size=9)))
    figure.update_layout(template="plotly_white", xaxis_title=label(x), yaxis_title=label(y),
                         legend_title="完整多维3σ判据状态", margin=dict(t=25),
                         meta=dict(group_key=uid, projection_only=True, N_requested=len(frame),
                                   N_finite_projection=n_finite, N_displayed=len(visible), x=x, y=y))
    return scientific_axes(figure)


def _projection_view(evaluation, prefix):
    """Projection controls never query, resample, or recalculate compatibility."""
    metadata = evaluation.get("metadata", {})
    references = evaluation.get("reference_samples", {})
    with st.expander("查看 3σ 框投影"):
        if not references or not any(references.values()):
            st.info("此结果没有保存参考坐标中的逐次 MC 特征，不能绘制框投影；汇总结果仍可查看。")
            return
        summary = _frame(evaluation.get("summary"))
        models = {model.get("group_uid", model["group_key"]): model for model in metadata.get("model_snapshot", [])}
        branch = st.selectbox("框投影的距离来源", list(references), key=prefix + "plot_branch")
        eligible = []
        for uid, model in models.items():
            if len(model.get("fields", [])) < 2 or model.get("reference_profile_id") not in references[branch]:
                continue
            if not summary.empty and "group_uid" in summary:
                rows = summary[summary.group_uid.eq(uid)]
                if "distance_source" in rows:
                    rows = rows[rows.distance_source.eq(branch)]
                if not rows.status.isin(["complete", "partial"]).any():
                    continue
            eligible.append(uid)
        if not eligible:
            st.info("当前分支没有已对齐且包含两个比较参数的参考模型。")
            return
        uid = st.selectbox("框投影的文献团块", eligible, key=prefix + "plot_group",
                           format_func=lambda key: models[key].get("display_name", key) + " · " + _text(_pick(models[key], "reference", "catalogue_id")))
        model = models[uid]
        fields = model["fields"]
        if model.get("reference_basis") == "published_group_summary":
            st.caption(f"参考框采用文献群均值 ±3σ；{model['reference']} · {model['source_table']}，"
                       f"文献群样本数 {model['n_reference']}。σ 为作者报告的群弥散。")
            with st.container(border=True):
                st.dataframe(pd.DataFrame([dict(
                    变量=field, 文献均值=model["center"][field], σ=model["scales"][field],
                    下界=model["center"][field]-3*model["scales"][field],
                    上界=model["center"][field]+3*model["scales"][field],
                    单位=model["units"][field]) for field in fields]),
                    hide_index=True, use_container_width=True)
                st.caption(model["notes"])
                st.markdown(f"[原始文献]({model['reference_url']}) · [数据表]({model['source_url']})")
            if model.get("member_count_conflict"):
                st.warning(f"该文献群汇总的样本数为 {model['n_reference']}，成员表有 {model['n_members']} 条记录；"
                           "选框采用群汇总，成员交叉匹配保留原始成员表，两者计数不一致尚未解决。")
        elif model.get("catalogue_id") == "Zepeda2023":
            st.warning("这是已停用的 Zepeda2023 逐星重建参考框，中心与弥散不可靠；"
                       "请重新计算 DTG 相容度，改用文献群汇总。无需重跑恒星 MC。")
        with st.form(prefix + "plot_form"):
            left, right = st.columns(2)
            x = left.selectbox("框投影 X", fields, key=prefix + "plot_x")
            y = right.selectbox("框投影 Y", fields, index=1, key=prefix + "plot_y")
            draw = st.form_submit_button("绘制已有 MC 与3σ框")
        evaluation_id = evaluation.get("evaluation_id", metadata.get("evaluation_id", "current"))
        if draw:
            try:
                features = references[branch][model["reference_profile_id"]]
                flags = evaluation.get("flags", {}).get(branch)
                figure = box_projection(features, flags, model, x, y)
                st.session_state["_literature_projection"] = dict(
                    evaluation_id=evaluation_id, group_key=uid, branch=branch, figure=figure,
                )
                st.session_state.pop("_literature_projection_html", None)
            except Exception as exc:
                error_message(exc)
        plot = st.session_state.get("_literature_projection")
        if plot and plot["evaluation_id"] == evaluation_id and plot["group_key"] == uid and plot["branch"] == branch:
            figure = plot["figure"]
            st.plotly_chart(figure, use_container_width=True, key=prefix + "plot",
                            config={"displaylogo": False, "toImageButtonOptions": {"format": "png"}})
            count = figure.layout.meta
            st.caption(f"二维投影仅展示框的两个方向；点的颜色采用完整多维判断，相容度不变。复用已有 MC；二维有效 {count['N_finite_projection']}/{count['N_requested']}，显示 {count['N_displayed']} 点。")
            if st.button("准备框投影 HTML（仅内存）", key=prefix + "plot_html"):
                st.session_state["_literature_projection_html"] = dict(
                    evaluation_id=evaluation_id, group_key=uid, branch=branch,
                    data=figure.to_html(include_plotlyjs=True, full_html=True).encode("utf-8"),
                )
            prepared = st.session_state.get("_literature_projection_html")
            if prepared and all(prepared[k] == plot[k] for k in ("evaluation_id", "group_key", "branch")):
                st.download_button("下载框投影 HTML", prepared["data"], file_name="literature_3sigma_box.html",
                                   mime="text/html", key=prefix + "plot_download")


def _coverage(status):
    coverage = status.get("coverage", [])
    if isinstance(coverage, dict):
        coverage = coverage.get("catalogues", coverage.get("coverage_catalogues", [coverage]))
    frame = _frame(coverage)
    with st.expander("已接入目录与覆盖范围"):
        st.caption("参考目录版本：" + _text(status.get("version", "未生成")))
        _notes(status.get("notes"))
        if not frame.empty:
            st.dataframe(frame, hide_index=True, use_container_width=True)


def _kind_registered(status, kind):
    counts = status.get("kind_counts")
    if isinstance(counts, dict) and kind in counts:
        value = counts[kind]
        if isinstance(value, dict):
            value = value.get("groups", value.get("members", value.get("catalogues", 0)))
        return bool(value)
    coverage = status.get("coverage", [])
    if isinstance(coverage, dict):
        coverage = coverage.get("catalogues", coverage.get("coverage_catalogues", []))
    frame = _frame(coverage)
    return bool(frame["kind"].eq(kind).any()) if "kind" in frame else None


def _membership(target, status, prefix):
    from . import service

    st.subheader("文献成员查询 · DTG / 星流")
    st.markdown('<span id="literature-crossmatch"></span>',unsafe_allow_html=True)
    st.caption("查询作者已经发表的分类；与距离、RV 和当前 MC 采用值独立。")
    from .inventory_ui import inventory_panel
    inventory_panel(status, prefix)
    radius = st.number_input(
        "星流成员坐标匹配半径 [arcsec]", min_value=.1, max_value=60., value=2., step=.1,
        key=prefix + "radius", help="用 RA、Dec 搜索缺少可比较 Gaia ID 的星流文献成员候选。Gaia ID 匹配独立于此半径。",
    )
    signature = service.membership_query_signature(target, radius)
    if not target:
        st.info("确认目标后，可以独立检索已接入的 DTG／星流成员表。")
    if st.button("检索 DTG／星流文献成员", disabled=not bool(target), key=prefix + "query"):
        try:
            with st.spinner("检索已接入成员表并核对身份关联…"):
                payload = service.query_memberships(target,coordinate_radius_arcsec=radius)
            st.session_state["_literature_member_query"] = {
                "target_signature": signature, "target": dict(target),
                "catalogue_version": status.get("version"), "payload": payload,
            }
        except Exception as exc:
            error_message(exc)
    query = st.session_state.get("_literature_member_query")
    if not query:
        return
    if query["target_signature"] != signature:
        st.warning("已有文献查询不对应当前目标，请点击检索按钮更新。")
        return
    if query.get("catalogue_version") != status.get("version"):
        st.warning("成员目录版本已有变化；下方仍为上次查询结果，请重新检索更新。")
    payload = query["payload"]
    query_status = payload.get("status", "complete")
    text = MEMBER_STATUS_LABELS.get(query_status, query_status)
    if query_status in {"ambiguous", "identity_ambiguous", "identity_unresolved", "request_failed", "unsupported_release"}:
        st.warning(text)
    else:
        st.caption("查询状态：" + text)
    _notes(payload.get("notes"))
    matches = _frame(payload.get("matches"))
    for tab, kind in zip(st.tabs(["DTG 文献结果", "星流文献结果"]), ("dtg", "stream")):
        with tab:
            current = _kind_frame(matches, kind)
            if not current.empty:
                higher_level = current.iloc[:0]
                if kind == "dtg" and "group_level" in current:
                    is_higher_level = current["group_level"].eq("higher_level_group").fillna(False)
                    higher_level = current.loc[is_higher_level]
                    current = current.loc[~is_higher_level]
                if not current.empty:
                    shown = membership_view(current)
                    st.dataframe(shown, hide_index=True, use_container_width=True, column_config=_links(shown))
                if not higher_level.empty:
                    with st.expander("上级组文献记录", expanded=current.empty):
                        shown = membership_view(higher_level)
                        st.dataframe(shown, hide_index=True, use_container_width=True, column_config=_links(shown))
                if kind=='stream':
                    st.markdown('[返回上方选择「星流轨迹匹配」](#dtg-stream-associations)')
                    st.caption('文献身份记录独立于轨迹空间筛选；即使没有通过筛选，仍保留这里的原始记录。相关轨迹按登记名称关联，未强配有争议的别名。')
            elif kind == "stream":
                if _kind_registered(status, "stream") is False:
                    st.info("星流成员结果显示于此。当前尚未接入已验证的星流成员目录；新增目录后将与 DTG 同时检索。")
                else:
                    st.info("未在当前收录文献中找到匹配记录；这不能判定该星不是星流成员。当前接入范围见目录清单。")
            else:
                st.info("当前收录的 DTG 成员表未发现可靠身份命中；这不能判定该星不是相关团块成员。")
    if not matches.empty:
        st.download_button("下载文献成员查询 CSV", matches.to_csv(index=False).encode("utf-8-sig"),
                           file_name="literature_membership_matches.csv", mime="text/csv", key=prefix + "csv")
        with st.expander('原始成员定义、身份与文献记录'):
            if st.button('展开全部文献身份明细',key=prefix+'records'):
                st.json(clean(matches.to_dict('records')),expanded=False)
    with st.expander("身份关联与查询出处"):
        if st.button("查看查询元数据", key=prefix + "metadata"):
            st.json(clean(payload.get("metadata", {})), expanded=False)


def _compatibility(result, status, prefix, current_fingerprint, result_identity):
    from . import service

    st.subheader("DTG · 3σ 相容度")
    st.warning(WARNING)
    st.caption("DTG 比较已将同一批观测 MC 重算到各已核准文献的参考引力势、太阳参数和符号；不直接混比不同势的聚类参数。")
    if result is None:
        st.info("先完成或加载 MC 结果，再点击按钮计算文献团块相容度。")
        return
    input_fingerprint = result_identity or service.result_fingerprint(result)
    config = result.get("config", {})
    persistent = result.get("persistent", True)
    if not persistent:
        st.caption("沿用本次不保存设置：相容度结果仅保留在会话内存中，可主动下载。")
    if current_fingerprint and current_fingerprint != config.get("config_fingerprint"):
        st.warning("当前查看的 MC 不对应页面当前配置；以下相容度始终使用这次 MC 及其原始配置。")
    first, second = st.columns(2)
    if first.button("计算 DTG 3σ 相容度", disabled=not bool(result.get("samples")), key=prefix + "evaluate"):
        try:
            with st.spinner("复用本次联合 MC，比较已接入文献的 3σ 参考范围…"):
                evaluation = service.evaluate_result(result, prefilter=True)
            result["literature_association"] = evaluation
        except Exception as exc:
            error_message(exc)
    load_label = "加载已保存的 DTG 相容度" if persistent else "恢复本次会话相容度"
    if second.button(load_label, key=prefix + "load"):
        try:
            loaded = service.load_result_evaluation(result)
            if loaded is None:
                st.info("这次运行还没有保存的 DTG／星流相容度。" if persistent else "本次会话还没有已计算的相容度。")
            else:
                result["literature_association"] = loaded
        except Exception as exc:
            error_message(exc)
    evaluation = result.get("literature_association")
    if not evaluation:
        return
    metadata = evaluation.get("metadata", {})
    saved_fingerprint = evaluation.get("input_fingerprint", metadata.get("input_fingerprint"))
    saved_version = metadata.get("catalogue_version", evaluation.get("catalogue_version"))
    if saved_fingerprint != input_fingerprint:
        st.warning("下方相容度不对应当前 MC 样本或配置，请点击计算按钮更新；历史结果仍保留。")
    if saved_version != status.get("version"):
        st.warning("下方相容度使用了不同版本的参考目录，请重新计算更新。")
    summary = _frame(evaluation.get("summary"))
    current = _kind_frame(summary, "dtg")
    if current.empty:
        st.info("没有可显示的 DTG 模型结果，请查看参考条件与失败说明。")
    else:
        show_all = st.checkbox("显示全部模型状态（包括未对齐／不可评估）", key=prefix + "dtgall")
        if not show_all and "status" in current:
            valid_states = {"complete", "partial", "prefiltered", "prefiltered_no_overlap"}
            current = current[current["status"].isin(valid_states)]
        if current.empty:
            st.info("尚无参考条件已对齐的模型。勾选上方选项查看各目录未评估的原因。")
        else:
            sort_col = next((name for name in ("fraction", "compatibility_fraction", "fraction_lower_bound")
                             if name in current and pd.to_numeric(current[name], errors="coerce").notna().any()), None)
            if sort_col:
                current = current.sort_values(sort_col, ascending=False, kind="stable", na_position="last")
            shown = compatibility_view(current)
            st.dataframe(shown, hide_index=True, use_container_width=True, column_config=_links(shown))
    st.caption("各团块可以重叠；不将不同文献或分组方案的相容度归一化为总和 100%。未确定样本单独记录，不默认为不相容。")
    st.caption("参考成员较少时，中心值和散布可能不稳定；请同时查看参考成员数。不同参数组合的结果应分别判断。")
    _notes(metadata.get("notes"))
    _projection_view(evaluation, prefix)
    st.download_button("下载 DTG 3σ 相容度 CSV", summary.to_csv(index=False).encode("utf-8-sig"),
                       file_name="literature_3sigma_compatibility.csv", mime="text/csv", key=prefix + "csv")
    st.download_button("下载相容度元数据 JSON", json.dumps(clean(metadata), ensure_ascii=False, indent=2, default=str).encode("utf-8"),
                       file_name="literature_3sigma_metadata.json", mime="application/json", key=prefix + "json")
    with st.expander("参考范围、字段和模型条件"):
        st.caption("逐星资料采用群中值及样本标准差；文献汇总保留作者中心和散布定义。"
                   "Zepeda2023 使用 Tables 5/14/17 的群均值和弥散，未使用不一致的逐星重建值。参考范围不是拟合的高斯分布。")
        if st.button("查看相容度元数据", key=prefix + "metadata"):
            st.json(clean(metadata), expanded=False)


def render_associations(target=None, config=None, result=None, current_fingerprint=None,
                        mode="all", result_identity=None):
    """Render the literature panels and return the DTG tab for run file downloads."""
    from . import service

    if mode not in {"all", "membership", "compatibility"}:
        raise ValueError("Unknown literature association panel mode")
    config = config or (result or {}).get("config", {})
    target = target or config.get("target")
    try:
        status = service.catalogue_status()
    except Exception as exc:
        st.error("文献参考目录暂不可用；未查询或计算。")
        error_message(exc)
        return
    if mode == "membership":
        _membership(target, status, "literature_membership_members_")
        return
    from ..streams.ui import result_panel

    st.subheader("DTG 与星流关联", anchor="dtg-stream-associations")
    comparison_tabs = ["DTG 3σ 相容度", "星流轨迹匹配"]
    if mode == "all":
        members, dtg, streams = st.tabs(["文献成员交叉匹配", *comparison_tabs])
        with members:
            run_target = config.get("target")
            if target and run_target and (target.get("release"), target.get("source_id")) != (run_target.get("release"), run_target.get("source_id")):
                st.caption(f"文献查询使用 Gaia {target.get('release')} {target.get('source_id')}。"
                           f"相容度使用已加载 MC 的 Gaia {run_target.get('release')} {run_target.get('source_id')}。")
            _membership(target, status, "literature_membership_members_")
    else:
        dtg, streams = st.tabs(comparison_tabs)
    with dtg:
        _compatibility(result, status, "literature_compatibility_compat_", current_fingerprint, result_identity)
        _coverage(status)
    with streams:
        result_panel(result, target=target)
    return dtg
