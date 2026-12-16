import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy.stats import spearmanr, mannwhitneyu
import plotly.express as px


def order_scores(order_name, df, score_name):
    pgsn = {
        'name': [i.split('/')[-1].split('_')[0] for i in order_name[0]],
        'order': list(range(len(order_name[0]))),
    }
    pgsn['name'].append(score_name)
    pgsn['order'].append(len(order_name[0]))
    pgsn = pd.DataFrame(pgsn)

    df = df.merge(pgsn, left_on='model', right_on='name').sort_values('order')
    return df


def auc_forestplot(
    df,
    title,
    rope='02',
    palette=['Lightblue', 'blue'],
    external_set=None,
):
    """
    df = order_scores(pgs, df, 'T2DGGI_EUR')
    fig = auc_forestplot(df, 'type 2 diabetes; EUR-like only')
    fig.show()
    """
    df = df.copy()
    df['error_plus'] = df['upper'] - df['mean']
    df['error_minus'] = df['mean'] - df['lower']
    df['status'] = df[f'ROPE_{rope}'].astype(str)
    if isinstance(external_set, list):
        df['status'] = '0'
        df.loc[df['model'].isin(external_set), 'status'] = '1'
    df['AUC'] = df['mean']
    df['PGS'] = df['model']

    fig = px.scatter(
        df,
        x='PGS',
        y='AUC',
        error_y='error_plus',
        error_y_minus='error_minus',
        color='status',
        height=96 * 4,
        width=96 * 12,
        template='plotly_white',
        color_discrete_sequence=palette,
    )
    fig.update_layout(
        showlegend=False,
        title={'text': title, 'x': 0.5, 'y': 0.9},
        font=dict(family='Arial', size=12, color='black'),
    )
    return fig


def compile_published_score_df(
    rope_df,
    published_path,
    tail,
    new_score,
    anc_filtering=None,
    rope='02',
    scores_to_flip=None,
    external_set=None,
    anc: pd.DataFrame = None,
    id_col='IID',
    score_col='zscore_PCadj',
    ancestry_col='ancestry_pred_other',
):
    """
    anc: DataFrame containing ancestry information (indexed by person ID, with column `ancestry_col`).
    """
    pgsraw = None

    if isinstance(external_set, list):
        rope_df = rope_df[rope_df['model'].isin(external_set)]
    else:
        rope_df = rope_df[rope_df[f'ROPE_{rope}'] == 1]

    for i in rope_df['model']:
        if i != new_score:
            pgsstand = pd.read_table(f'{published_path}/{i}_{tail}')
            if isinstance(anc_filtering, str):
                if anc is None:
                    raise ValueError('`anc` DataFrame must be provided when `anc_filtering` is set.')
                pop = anc[anc[ancestry_col] == anc_filtering]
                pgsstand = pgsstand[pgsstand[id_col].isin(pop.index)].set_index(id_col)
            else:
                pgsstand = pgsstand.set_index(id_col)

            if isinstance(scores_to_flip, list) and i in scores_to_flip:
                pgsstand[score_col] = -pgsstand[score_col]

            pgsstand['z'] = (pgsstand[score_col] - pgsstand[score_col].mean()) / pgsstand[score_col].std()
            pgsstand = pgsstand[['z']]

            if pgsraw is None:
                pgsraw = pgsstand.copy()
                pgsraw.columns = [f'{i}']
            else:
                pgsraw[f'{i}'] = pgsstand['z']

    return pgsraw


def convert_published_to_percentiles(pgsraw, id_col='IID'):
    """
    pgspercentiles = convert_published_to_percentiles(pgsstand)
    """
    pgspercentiles = None

    for i in pgsraw.columns:
        pgsstand = pgsraw[[i]].sort_values(i, ascending=True).reset_index()
        pgsstand['id'] = pgsstand.index + 1
        pgsstand['percentile'] = pgsstand['id'] / len(pgsstand)
        pgsstand = pgsstand.set_index(id_col)[['percentile']]

        if pgspercentiles is None:
            pgspercentiles = pgsstand.copy()
            pgspercentiles.columns = [f'{i}_percentile']
        else:
            pgspercentiles[f'{i}_percentile'] = pgsstand['percentile']

    return pgspercentiles


def spearman_heatmap(
    published_percentiles_df,
    new_score_df,
    new_score_name,
    palette=px.colors.sequential.Blues,
    rangev=None,
):
    new_score_df = new_score_df.copy()
    score_col = new_score_df.columns[0]
    new_score_df = new_score_df.sort_values(score_col, ascending=True)
    new_score_df['rank'] = range(len(new_score_df))
    new_score_df['percentile'] = new_score_df['rank'] / len(new_score_df)

    temp = published_percentiles_df.copy()
    temp[f'{new_score_name}_percentile'] = new_score_df['percentile']

    corr = temp.corr(method='spearman').round(2)
    corr.columns = [i.split('_')[0] for i in corr.columns]
    corr.index = corr.columns

    allrho = []
    cols = temp.columns
    ncols = len(cols)
    for i in range(ncols):
        for j in range(i + 1, ncols):
            rho, _ = spearmanr(temp[cols[i]], temp[cols[j]])
            allrho.append(rho)
    print(f'spearman mean: {np.mean(allrho)}; min: {np.min(allrho)}; max: {np.max(allrho)}')

    if isinstance(rangev, list):
        fig = px.imshow(corr, text_auto=True, color_continuous_scale=palette, range_color=rangev)
    else:
        fig = px.imshow(corr, text_auto=True, color_continuous_scale=palette)

    fig.update_layout(
        height=96 * 5.5,
        width=96 * 5.5,
        font=dict(family='Arial', size=12, color='black'),
    )
    return fig, temp


def create_upset(published_percentiles_df, new_score_df, new_score_name, cutoff=0.98):
    new_score_df = new_score_df.copy()
    score_col = new_score_df.columns[0]
    new_score_df = new_score_df.sort_values(score_col, ascending=True)
    new_score_df['rank'] = range(len(new_score_df))
    new_score_df['percentile'] = new_score_df['rank'] / len(new_score_df)

    temp = published_percentiles_df.copy()
    temp[f'{new_score_name}_percentile'] = new_score_df['percentile']

    forupset = (temp > cutoff).astype(int)
    forupset = forupset[forupset.sum(axis=1) > 0]
    forupset.columns = [i.split('_')[0] for i in forupset.columns]

    names = forupset.columns
    return forupset, names


def prep_for_range_overlap(
    pgsstand,
    prscs_pgs,
    pop=None,
    anc: pd.DataFrame = None,
    ancestry_col='ancestry_pred_other',
):
    """
    anc: DataFrame containing ancestry information (indexed by person ID, with column `ancestry_col`).
    """
    forplot = {'percentile': [], 'ALLrange': [], 'PGSrange': [], 'range': []}

    prscs_pgs = prscs_pgs.copy()
    if isinstance(pop, str):
        if anc is None:
            raise ValueError('`anc` DataFrame must be provided when `pop` is set.')
        prscs_pgs = prscs_pgs[prscs_pgs.index.isin(anc[anc[ancestry_col] == pop].index)]

    for k in prscs_pgs.columns:
        prscs_pgs[k] = (prscs_pgs[k] - prscs_pgs[k].mean()) / prscs_pgs[k].std()
    mean_prscs = prscs_pgs.mean(axis=1)

    for i in range(100):
        start = i / 100
        end = (i + 1) / 100
        start_quant = mean_prscs.quantile(start)
        end_quant = mean_prscs.quantile(end)
        samps = mean_prscs[(mean_prscs >= start_quant) & (mean_prscs < end_quant)]

        prscs_pgs_samps = prscs_pgs[prscs_pgs.index.isin(samps.index)]
        allprscsz = prscs_pgs_samps.to_numpy().ravel()

        pgspercentiles_samps = pgsstand[pgsstand.index.isin(samps.index)]
        allpgsperc = pgspercentiles_samps.to_numpy().ravel()

        for name in [25, 50, 75, 90, 95]:
            lowert = 50 - name / 2
            uppert = 50 + name / 2
            lowerALL, upperALL = np.percentile(allprscsz, [lowert, uppert])
            lowerPGS, upperPGS = np.percentile(allpgsperc, [lowert, uppert])

            forplot['percentile'].append(end)
            forplot['ALLrange'].append(upperALL - lowerALL)
            forplot['PGSrange'].append(upperPGS - lowerPGS)
            forplot['range'].append(f'{name}%')

    return pd.DataFrame(forplot)


def create_range_plot(
    forplot,
    palette=px.colors.qualitative.Vivid,
    title=None,
    maxv=2.6,
    trait='T2D',
):
    X = sm.add_constant(forplot[['PGSrange']])
    y = forplot['ALLrange']

    model = sm.OLS(y, X).fit()
    print(model.params)
    print(model.conf_int())

    fig = px.scatter(
        forplot,
        x='PGSrange',
        y='ALLrange',
        color='range',
        labels={
            'PGSrange': f'empirical range of {trait} PGS',
            'ALLrange': f'predicted range of {trait} PGS',
            'range': 'k credible range',
        },
        color_discrete_sequence=palette,
    )
    fig.update_layout(
        height=96 * 3,
        width=96 * 3.7,
        template='simple_white',
        font=dict(family='Arial', size=12, color='black'),
    )
    if isinstance(title, str):
        fig.update_layout(title=title)

    fig.add_shape(
        type='line',
        x0=0,
        x1=maxv,
        y0=0,
        y1=maxv,
        line=dict(color='grey', width=3, dash='dash'),
    )
    return fig


def calculate_risk_confidence(
    prscs_df,
    pgspercentiles,
    cutoff=0.98,
    pop=None,
    anc: pd.DataFrame = None,
    ancestry_col='ancestry_pred_other',
):
    """
    anc: DataFrame containing ancestry information (indexed by person ID, with column `ancestry_col`).
    """
    prscs_df = prscs_df.copy()
    if isinstance(pop, str):
        if anc is None:
            raise ValueError('`anc` DataFrame must be provided when `pop` is set.')
        prscs_df = prscs_df[prscs_df.index.isin(anc[anc[ancestry_col] == pop].index)]

    mean_prscs = prscs_df.mean(axis=1)
    lbound_prscs = mean_prscs.quantile(cutoff)

    output_prscs = pd.DataFrame(index=prscs_df.index)
    output_prscs.index.name = 'id'
    output_prscs['conf'] = 100 * (prscs_df > lbound_prscs).sum(axis=1) / prscs_df.shape[1]
    output_prscs['post_mean'] = mean_prscs

    output_prscs['stability'] = 100 * (pgspercentiles > cutoff).sum(axis=1) / len(pgspercentiles.columns)
    output_prscs['mean_perc'] = pgspercentiles.mean(axis=1)
    output_prscs['std_perc'] = pgspercentiles.std(axis=1)

    output_prscs['emerge'] = (output_prscs['post_mean'] > lbound_prscs).astype(int)
    output_prscs['hc'] = (output_prscs['conf'] > 95).astype(int)
    output_prscs['mhc'] = ((output_prscs['conf'] > 75) & (output_prscs['conf'] <= 95)).astype(int)
    output_prscs['mc'] = ((output_prscs['conf'] > 50) & (output_prscs['conf'] <= 75)).astype(int)
    output_prscs['lc'] = (output_prscs['conf'] <= 50).astype(int)

    return output_prscs


def create_confidence_plots(
    output_prscs,
    stratify='rc',
    ancestry_inclusion=False,
    palette=['#dedede', '#008c9b', '#00afb2', '#00ccbe'],
    anc: pd.DataFrame = None,
    anc_id_col='research_id',
    ancestry_col='ancestry_pred_other',
    ancestry_map=None,
    baseline_label='eMERGE<br>high PGS risk',
):
    """
    anc: DataFrame containing ancestry information (with person ID column/index `anc_id_col` and ancestry column `ancestry_col`).
    ancestry_map: Optional dict mapping raw ancestry codes to display labels
                  (defaults to {'eur': 'EUR-like only', 'amr': 'AMR-like only', 'afr': 'AFR-like only'}).
    """
    if ancestry_map is None:
        ancestry_map = {
            'eur': 'EUR-like only',
            'amr': 'AMR-like only',
            'afr': 'AFR-like only',
        }

    frames = []
    for i in ['emerge', 'hc', 'mhc', 'mc', 'lc']:
        tdf = output_prscs[output_prscs[i] == 1][
            ['conf', 'stability', 'mean_perc', 'std_perc', 'post_mean']
        ].copy()
        tdf['rc'] = i
        frames.append(tdf)
    forplot = pd.concat(frames)

    def _print_group_stats(df_sub):
        for i in ['emerge', 'hc', 'mhc', 'mc']:
            sub = df_sub[df_sub['rc'] == i]
            print(i)
            print(sub['stability'].mean())
            print(sub['stability'].std())
            n_zero = (sub['stability'] == 0).sum()
            print(n_zero)
            print(n_zero / len(sub) if len(sub) > 0 else np.nan)

        for label, g1, g2 in [('hc vs mhc', 'hc', 'mhc'), ('hc vs mc', 'hc', 'mc'), ('mc vs mhc', 'mc', 'mhc')]:
            print(label)
            print(mannwhitneyu(df_sub[df_sub['rc'] == g1]['stability'], df_sub[df_sub['rc'] == g2]['stability']))

    if ancestry_inclusion:
        if anc is None:
            raise ValueError('`anc` DataFrame must be provided when `ancestry_inclusion=True`.')
        forplot = forplot.reset_index()
        anc_df = anc.reset_index(drop=False)[[anc_id_col, ancestry_col]]
        forplot = forplot.merge(anc_df, left_on='id', right_on=anc_id_col)

        tforplot = forplot.copy()
        tforplot[ancestry_col] = 'all participants'

        forplot[ancestry_col] = forplot[ancestry_col].replace(ancestry_map)
        keep_labels = list(ancestry_map.values())
        sub_pops = [forplot[forplot[ancestry_col] == lbl] for lbl in keep_labels if (forplot[ancestry_col] == lbl).any()]
        forplot = pd.concat([tforplot] + sub_pops, ignore_index=True)

        for pop in ['all participants'] + [lbl for lbl in keep_labels if (forplot[ancestry_col] == lbl).any()]:
            print(pop)
            _print_group_stats(forplot[forplot[ancestry_col] == pop])
    else:
        _print_group_stats(forplot)

    fig = px.box(
        forplot[forplot['rc'] != 'lc'],
        x='rc',
        y='stability',
        color=stratify,
        height=96 * 3,
        width=96 * 6,
        color_discrete_sequence=palette,
        template='plotly_white',
        labels={
            'rc': 'Risk classification with a novel PGS',
            'stability': 'Stability of PGS risk<br>classification',
        },
    )
    fig.update_layout(
        showlegend=False,
        xaxis=dict(
            tickvals=[0, 1, 2, 3],
            ticktext=[
                baseline_label,
                'High<br>Confidence',
                'Medium-High<br>Confidence',
                'Medium<br>Confidence',
            ],
        ),
        font=dict(family='Arial', size=12, color='black'),
    )

    for i, trace in enumerate(fig.data):
        trace.fillcolor = palette[i % len(palette)]
        trace.line.color = 'black'
        trace.line.width = 2

    return fig


def rank_vs_confidence_stratification(
    prscs_df,
    conf_values,
    pop=None,
    cutoff=0.98,
    anc: pd.DataFrame = None,
    ancestry_col='ancestry_pred_other',
    id_col='id',
):
    """
    anc: DataFrame containing ancestry information (indexed by person ID, with column `ancestry_col`).
    """
    prscs_df = prscs_df.copy()
    if isinstance(pop, str):
        if anc is None:
            raise ValueError('`anc` DataFrame must be provided when `pop` is set.')
        prscs_df = prscs_df[prscs_df.index.isin(anc[anc[ancestry_col] == pop].index)]

    mean_prscs = prscs_df.mean(axis=1)

    hc_df = conf_values[conf_values['hc'] == 1]
    pgsconf_hrisk = hc_df[id_col].to_list() if id_col in hc_df.columns else hc_df.index.to_list()
    rank_order = mean_prscs.sort_values(ascending=False)[:len(pgsconf_hrisk)].index.to_list()

    return rank_order, pgsconf_hrisk


def agreement_rank_vs_confidence(rank_order, pgsconf_hrisk, output_prscs, id_col='id'):
    id_series = output_prscs[id_col] if id_col in output_prscs.columns else output_prscs.index
    forplot = {'stability': [], 'mean_perc': [], 'std_perc': [], 'prscs_conf': [], 'group': []}

    groups = [
        ('rank-only', set(rank_order) - set(pgsconf_hrisk)),
        ('conf-only', set(pgsconf_hrisk) - set(rank_order)),
        ('both', set(pgsconf_hrisk) & set(rank_order)),
    ]
    for label, ids in groups:
        tdf = output_prscs[id_series.isin(ids)]
        forplot['stability'] += tdf['stability'].to_list()
        forplot['mean_perc'] += tdf['mean_perc'].to_list()
        forplot['std_perc'] += tdf['std_perc'].to_list()
        forplot['prscs_conf'] += tdf['conf'].to_list()
        forplot['group'] += [label] * len(tdf)

    forplot = pd.DataFrame(forplot)

    for label, g1, g2 in [
        ('hc vs ro', 'rank-only', 'conf-only'),
        ('hc vs both', 'both', 'conf-only'),
        ('rank vs both', 'both', 'rank-only'),
    ]:
        print(label)
        print(mannwhitneyu(forplot[forplot['group'] == g1]['stability'], forplot[forplot['group'] == g2]['stability']))

    palette = ['#FF6692', '#00b3c7', '#b6c4ee']
    fig = px.box(
        forplot,
        x='group',
        y='stability',
        height=96 * 4,
        width=96 * 3,
        color='group',
        template='plotly_white',
        labels={
            'group': '',
            'stability': 'Stability of PGS risk<br>classification',
        },
        color_discrete_sequence=palette,
    )
    fig.update_layout(
        showlegend=False,
        yaxis_range=[0, 101],
        xaxis=dict(
            tickvals=[0, 1, 2],
            ticktext=['Rank<br>Order only', 'High<br>Confidence only', 'Both'],
        ),
        font=dict(family='Arial', size=12, color='black'),
    )

    for i, trace in enumerate(fig.data):
        trace.fillcolor = palette[i % len(palette)]
        trace.line.color = 'black'
        trace.line.width = 2

    return fig


def ma_equivalent_PGS_selection(
    file_template='T2D_ROPE_MA_{pop}only_performance.txt',
    pops=('EUR', 'AFR', 'AMR', 'ALL'),
    rope='02',
):
    passed_pgs = {}
    for a in pops:
        df = pd.read_table(file_template.format(pop=a))
        equiv = df[df[f'ROPE_{rope}'] == 1]['model']
        for i in equiv:
            passed_pgs[i] = passed_pgs.get(i, 0) + 1
    return [i for i, count in passed_pgs.items() if count == len(pops)]
