"""Activate the existing stream result slot; keep literature evidence separate."""
import pandas as pd
import streamlit as st
from ..common import dumps
from .catalogue import DATA,MODES,load_catalogue
from .service import evaluate_result,restore_evaluation,input_signature,summary_frame,literature_for_track
from .engine import UNITS, PHYSICAL_LIMITS, physical_differences
from . import VERSION


DISTANCE_COL = '距离相对差'
RV_COL = 'RV 差 [km/s]'
TANGENTIAL_COL = '切向速度矢量差 [km/s]'
RULE_COLUMNS = {'distance_relative_pct': (DISTANCE_COL, 'distance Δ [kpc]'),
                'rv': (RV_COL,), 'tangential_velocity': (TANGENTIAL_COL,)}


def _range(q):
    return '—' if not q or q['p50'] is None else f"{q['p50']:.5g} [{q['p16']:.5g}, {q['p84']:.5g}]"


def _show_table(rows, red_cells):
    frame = pd.DataFrame(rows)
    if red_cells:
        colors = pd.DataFrame('', index=frame.index, columns=frame.columns)
        for row, column in red_cells:
            colors.at[row, column] = 'color: #C62828'
        frame = frame.style.format(na_rep='—').apply(lambda _: colors, axis=None)
    st.dataframe(frame, use_container_width=True, hide_index=True)


def _window_panel(target, *, automatic, focus_detail):
    if not target or target.get('ra') is None or target.get('dec') is None:
        return
    identity = (target.get('release'), target.get('source_id'), target['ra'], target['dec'])
    if not automatic and st.session_state.get('_stream_window_target') != identity:
        if not st.button('查看目标周围 10° × 10° 星流天区图', key='stream_window_open'):
            return
        st.session_state['_stream_window_target'] = identity

    from .window import window_tracks
    from .plots import window_figure
    st.markdown('**目标周围 10° × 10° 星流天区图**')
    only_on = st.checkbox('天区图仅显示默认启用轨迹', key='stream_window_only_on')
    tracks = window_tracks(float(target['ra']), float(target['dec']))
    visible = [t for t in tracks if t['default_on'] or not only_on]
    st.caption(f"Gaia {target.get('release', '')} source id: {target.get('source_id', '')} · "
               f"ICRS ({target['ra']:.5f}°, {target['dec']:+.5f}°) · "
               f"{len({t['stream_id'] for t in visible})} 个星流名称，{len(visible)} 条可见轨迹")
    focus = None
    by_id = {t['track_id']: t for t in visible}
    focus_id = focus_detail['track']['track_id'] if focus_detail else None
    if focus_detail and focus_id not in by_id:
        reason = ('已按默认版本图层选项隐藏' if any(t['track_id'] == focus_id for t in tracks)
                  else '的中心线未出现在这个视场')
        st.caption(f"已展开的候选 {focus_id} {reason}，最近天球角距 {focus_detail['nearest']['angular_offset_deg']:.3f}°。")
    if visible:
        if focus_id in by_id:
            focus = by_id[focus_id]
        elif len(visible) > 1:
            selected = st.selectbox('标出角距的轨迹', list(by_id), key='stream_window_mark',
                                    format_func=lambda k: f"{k} · {by_id[k]['nearest']['angular_offset_deg']:.3f}°")
            focus = by_id[selected]
        else:
            focus = visible[0]
        offset = f"标注 {focus['track_id']} · 最近天球角距 {focus['nearest']['angular_offset_deg']:.3f}°"
        if focus['track_id'] == focus_id:
            q = focus_detail.get('three_dimensional', {}).get('position_3d')
            if q and q['p50'] is not None:
                offset += f" · 三维间距 {q['p50']:.4g} kpc（P16–P84 为 {q['p16']:.4g}–{q['p84']:.4g} kpc）"
        st.caption(offset)
        st.caption('红星标出目标。穿过视场的中心线按版本显示，实线为默认启用，虚线为其他版本。'
                   '悬停可读最近角距。MC 候选表采用运行轨迹比较时的天球筛选阈值。')
    else:
        st.info('当前显示条件下，没有星流中心轨迹穿过这个视场。')
    st.plotly_chart(window_figure(target, visible, focus), use_container_width=True, theme=None,
                    key='stream_sky_window', config={'displaylogo': False, 'toImageButtonOptions': {'format': 'png'}})


def result_panel(result, *, target=None):
    ss=st.session_state;cat=load_catalogue()
    st.markdown('<span id="stellar-stream-tracks"></span>',unsafe_allow_html=True)
    st.subheader('Stellar Streams — 轨迹匹配')
    st.caption(f"galstreams {cat['version']} · {cat['n_tracks']} 条轨迹／{cat['n_names']} 个登记名称 · 包含默认关闭轨迹。仅比较中心轨迹残差，不计算联合成员概率。")
    mode=st.selectbox('星流天球搜索模式',list(MODES),format_func=MODES.get,key='stream_search_mode')
    st.caption('自适应：可靠的星流横向角宽度 σφ₂ 使用 max(0.5°, 3σ)，其余 2°；5° 仅在扩展模式采用。所有通过天球初筛的轨迹均保留。')
    if st.button('使用已有 MC 比较星流轨迹',key='stream_track_compute',disabled=not bool(result and result.get('samples'))):
        try:
            with st.spinner('在连续球面轨迹上搜索最近位置，再比较同一批 MC…'):evaluate_result(result,mode)
        except Exception as exc:st.error(str(exc))
    evaluation=None
    if result:
        try:evaluation=restore_evaluation(result)
        except Exception as exc:st.error(str(exc))
    window_slot = st.container()
    confirmed = target
    window_target = target or (result or {}).get('config', {}).get('target')
    focus_detail = None
    if evaluation:
        if evaluation.get('version') != VERSION:
            st.warning('旧版轨迹结果未保存切向速度矢量差。点击「使用已有 MC 比较星流轨迹」即可补算。')
        elif input_signature(result,mode)!=evaluation['input_signature']:st.warning('轨迹结果不对应当前搜索设置／MC／数据版本，请点击比较按钮更新。')
        branches=evaluation['branches']
        branch=st.selectbox('轨迹结果距离来源',range(len(branches)),format_func=lambda i:branches[i]['distance_source'],key='stream_result_branch') if len(branches)>1 else 0
        data=branches[branch];details=data['details'];target=evaluation['target']
        window_target = target
        from ..associations.service import current_membership_matches
        query=ss.get('_literature_member_query')
        matches=current_membership_matches(query,target)
        if query and matches is None:
            st.caption('当前文献查询的目标观测或目录版本与此轨迹结果不一致；请在 Cross-match 区重新检索。')
        st.caption('距离相对差取 |P50(Δd)| / d轨迹，限值 25%。|P50(ΔRV)| 和 P50(切向速度矢量差) 的限值均为 40 km/s。'
                   '超过限值的数值标红，等于限值为边界。缺测显示「—」，保留所有通过天球筛选的候选。')
        rows, red_cells, flags = [], [], []
        for index, detail in enumerate(details):
            t=detail['track'];evidence=literature_for_track(matches,t)
            offsets = physical_differences(detail)
            high = {key for key, value in offsets.items() if value is not None and value > PHYSICAL_LIMITS[key]}
            flags.append(high)
            red_cells.extend((index, col) for key in high for col in RULE_COLUMNS[key])
            pct = offsets['distance_relative_pct']
            row={'Stream':t['stream_id'],'Track version':t['track_id'],
                 'Angular offset [deg]':detail['nearest']['angular_offset_deg'],'Search width [deg]':detail['search_width_deg'],
                 DISTANCE_COL:'—' if pct is None else f'{pct:.5g}%',
                 RV_COL:_range(detail['dimensions']['rv']['residual']),
                 TANGENTIAL_COL:_range(detail['three_dimensional'].get('tangential_velocity')),
                 '默认启用':t['default_on'],
                 'Literature':'尚未查询' if matches is None else str(len(evidence))+' 条独立文献身份记录'}
            for k,dim in detail['dimensions'].items():
                if k != 'rv':row[k+' Δ ['+UNITS[k]+']']=_range(dim['residual'])
            for k,q in detail['three_dimensional'].items():
                if k != 'tangential_velocity':row[k+' ['+UNITS[k]+']']=_range(q)
            rows.append(row)
        if rows:_show_table(rows, red_cells)
        else:st.info('当前空间阈值下没有候选；未按距离、自行或 RV 差异隐藏轨迹。')
        st.caption('数值显示 MC 中位数 [P16, P84]；“—”表示目标或局部轨迹缺数据。Literature 不表示成员概率，原始身份需查看交叉匹配。')
        if details:
            i=st.selectbox('展开星流轨迹',range(len(details)),format_func=lambda i:details[i]['track']['track_id'],key='stream_detail')
            detail=details[i];track=detail['track'];point=detail['nearest']
            focus_detail = detail
            st.markdown('**最近轨迹位置与逐维比较**')
            st.write(point)
            comparison, red_residuals = [], []
            for key,dim in detail['dimensions'].items():
                residual = _range(dim['residual'])
                if key == 'distance' and rows[i][DISTANCE_COL] != '—':
                    residual += f"（相对差 {rows[i][DISTANCE_COL]}）"
                if ('distance_relative_pct' if key == 'distance' else key) in flags[i]:
                    red_residuals.append((len(comparison), '差值MC'))
                comparison.append(dict(变量=key,单位=dim['unit'],目标采用值=dim['adopted_value'],采用误差=dim['adopted_error'],
                    目标MC=_range(dim['target']),轨迹局部值=dim['track_value'],差值MC=residual,Z=dim['Z'],
                    有效样本=dim['residual']['n_valid'],状态={'ok':'可比较','track_no_reliable_local_data':'星流轨迹无可靠数据','target_no_measurement':'目标恒星无测量信息'}[dim['status']]))
            _show_table(comparison, red_residuals)
            with st.expander('实际采用的观测量及距离／RV定义'):
                st.json({'target':target,'distance':detail['dimensions']['distance']['distance_definition'],
                         'final_rv':detail['dimensions']['rv']['rv_definition']},expanded=False)
            st.caption('Z 使用目标 MC 的 (P84−P16)/2 作为测量尺度；非高斯或非对称分布下不作严格高斯显著性解释。不添加未经核实的星流内禀速度弥散。')
            three_rows, red_velocities = [], []
            for k,q in detail['three_dimensional'].items():
                required = {'position_3d': ('distance',), 'tangential_velocity': ('distance', 'pmra', 'pmdec')}.get(k, detail['local'])
                source_ok = all(detail['local'][key]['value'] is not None for key in required)
                state='可比较' if q['n_valid'] else '星流轨迹缺少可靠维度' if not source_ok else '目标缺少有效测量／速度方向未定义'
                if k in flags[i]:
                    red_velocities.append((len(three_rows), 'MC'))
                three_rows.append(dict(变量='切向速度矢量差' if k=='tangential_velocity' else k,单位=UNITS[k],MC=_range(q),有效样本=q['n_valid'],状态=state))
            _show_table(three_rows, red_velocities)
            st.caption(detail['reference_frame'])
            st.caption('局部距离来源：'+track['distance_source_kind']+'；'+track['audit'].get('data_quality_notes',''))
            st.caption('轨迹类型／来源核查：'+track['provenance_kind']+'；原库分类='+track['audit'].get('track_type',''))
            construction=track.get('construction_documentation',{})
            if construction.get('text'):
                with st.expander('原库逐轨迹构造说明（含各维度的测量／拟合／预测来源）'):
                    st.code(construction['text'],language=None)
                    st.caption(construction['source_file']+' · SHA256 '+construction['sha256'])
            st.caption('宽度来源：'+str(track['sky_width']))
            reference=track['reference'];url=reference.get('adsurl') or ('https://doi.org/'+reference['doi'] if reference.get('doi') else '')
            if url:st.markdown(f"[{reference.get('title',track['track_id'])}]({url})")
            evidence=literature_for_track(matches,track)
            if not evidence.empty:
                from ..associations.ui import membership_view,_links
                shown=membership_view(evidence)
                st.markdown('**该目标在当前已查询文献中的关联记录**')
                st.dataframe(shown,use_container_width=True,hide_index=True,column_config=_links(shown))
            elif matches is None:st.info('文献交叉匹配尚未查询；轨迹比较不自动启动目录查询。')
            else:st.info('未在当前已查询的收录文献中找到该名称对应记录；这不能判为非成员。')
            st.markdown('[返回上方选择「文献成员交叉匹配」](#dtg-stream-associations)')
            if st.button('绘制局部天球轨迹',key='stream_plot'):
                from .plots import sky_plot
                ss['_stream_plot']=(evaluation['evaluation_id'],track['track_id'],sky_plot(target,detail))
            plot=ss.get('_stream_plot')
            if plot and plot[:2]==(evaluation['evaluation_id'],track['track_id']):
                st.plotly_chart(plot[2],use_container_width=True,config={'displaylogo':False,'toImageButtonOptions':{'format':'png'}})
                if st.button('准备星流轨迹图 HTML',key='stream_plot_export'):
                    data_html=plot[2].to_html(include_plotlyjs=True).encode();name='stream_tracks/'+evaluation['evaluation_id']+'/figures/'+track['track_id']+'.html'
                    if result.get('persistent',True):
                        from ..paths import inside_app
                        path=inside_app(result['path']/name);path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data_html)
                    else:
                        plots=result.setdefault('plots',{})
                        for k in [k for k in plots if k.startswith('stream_tracks/')]:plots.pop(k)
                        plots[name]=data_html
                    ss['_stream_html']=(evaluation['evaluation_id'],track['track_id'],data_html)
                prepared=ss.get('_stream_html')
                if prepared and prepared[:2]==plot[:2]:st.download_button('下载星流轨迹图 HTML',prepared[2],file_name='stream_track.html')
        st.download_button('下载星流轨迹残差 CSV',summary_frame(evaluation).to_csv(index=False).encode('utf-8-sig'),file_name='stream_track_residuals.csv')
        st.download_button('下载星流轨迹详情 JSON',dumps(evaluation).encode(),file_name='stream_track_details.json')
    with window_slot:
        if evaluation and confirmed and any(confirmed.get(k) != window_target.get(k)
                                            for k in ('release', 'source_id', 'ra', 'dec')):
            st.caption(f"下方候选表对应已加载 MC 的 Gaia {window_target.get('release')} {window_target.get('source_id')}。")
            view = st.radio('天区图目标', ('已加载 MC 目标', '当前确认目标'), horizontal=True, key='stream_window_target_choice')
            if view == '当前确认目标':
                window_target, focus_detail = confirmed, None
        _window_panel(window_target, automatic=evaluation is not None, focus_detail=focus_detail)
    catalogue_panel()


def catalogue_panel(prefix='stream'):
    ss=st.session_state
    with st.expander('全部星流与轨迹收录清单'):
        st.caption('登记名称和轨迹逐条保留；成员星表统一在 Cross-match 的“DTG／星流成员目录与收录清单”中查看。')
        for name,label in [('all_streams.csv','全部登记名称'),('track_inventory.csv','全部轨迹与宽度')]:
            if st.button('查看 '+label,key=prefix+'_inventory_'+name):ss['_'+prefix+'_inventory']=name
        chosen=ss.get('_'+prefix+'_inventory')
        if chosen:
            st.dataframe(pd.read_csv(DATA/chosen),use_container_width=True,hide_index=True)
            st.download_button('下载当前星流清单',(DATA/chosen).read_bytes(),file_name=chosen,key=prefix+'_inventory_download')
