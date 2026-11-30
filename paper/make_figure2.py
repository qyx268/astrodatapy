"""Make paper/figure2.png (Figure 2 of the paper): the rest-frame UV luminosity functions of galaxies and AGN as drawn by
astrodatapy's combine.ipynb, without its combined constraints.

Usage: python make_figure2.py [path/to/combine.ipynb]
(default: astrodatapy/utils/combine.ipynb of this repository; needs astrodatapy, matplotlib, scipy, astropy)
The notebook's own loading and plotting functions are used, so the figure matches the notebook.
"""
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NOTEBOOK = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', 'astrodatapy', 'utils', 'combine.ipynb')

g = {}
for cell in json.load(open(NOTEBOOK))['cells']:
    if cell['cell_type'] != 'code':
        continue
    src = ''.join(cell['source'])
    if 'export_combined_lf(' in src and 'def export_combined_lf' not in src:
        continue                                  # no JSON output
    if 'plot_lf_grid(' in src and 'def plot_lf_grid' not in src:
        src = src.split('plot_lf_grid(')[0]        # load the data, but do not draw
    exec(compile(src, NOTEBOOK, 'exec'), g)

plt.show = lambda *args, **kwargs: None
plt.rcParams.update({'font.size': 7, 'lines.markersize': 3.5})
groups = [(g['glf_uv_series'], g['glf_uv_markers'], g['GLF_COLOR'], 1),
          (g['qlf_uv_baseline'], g['qlf_uv_markers'], g['QLF_COLOR'], 3),
          (g['qlf_uv_comparison'], g['qlf_uv_markers'], g['QLF_COMPARISON_COLOR'], 3)]
if 'qlf_uv_not_combined' in g:
    groups.append((g['qlf_uv_not_combined'], g['qlf_uv_markers'], g['QLF_COMPARISON_COLOR'], 2))
fig, axes = g['plot_lf_grid'](
    g['UV_REDSHIFTS'], groups=groups, combined_groups=[],
    shape=(2, 4), figsize=(7.5, 5.6), xlim=g['UV_XLIM'], ylims=g['UV_YLIMS'],
    xlabel=r'$M_{\rm UV}$', ylabel=r'$\log_{10}[\phi/{\rm Mpc^{-3}\ mag^{-1}}]$',
    legend_axis=0, legend_kwargs={'loc': 'upper center', 'ncol': 7, 'fontsize': 5.5, 'columnspacing': 0.8,
                                  'handletextpad': 0.2, 'bbox_to_anchor': (0.5, 1.0), 'frameon': False},
    gridspec_kw={'height_ratios': [9, 11]}, figure_legend=True,
    adjust={'top': 0.83, 'bottom': 0.08, 'left': 0.08, 'right': 0.99, 'hspace': 0.03, 'wspace': 0.03},
)
# paper sizes: smaller axis labels away from the panels, and no tick labels at the shared panel edges
fig.supxlabel(r'$M_{\rm UV}$', fontsize=9, y=0.01)
fig.supylabel(r'$\log_{10}[\phi/{\rm Mpc^{-3}\ mag^{-1}}]$', fontsize=9, x=0.01)
for ax in axes:
    ax.set_xticks([-15, -20, -25])
fig.savefig(os.path.join(HERE, 'figure2.png'), dpi=300)
glf = {g['reference_marker_key'](s.label) for s in g['glf_uv_series']}
qlf = {g['reference_marker_key'](s.label) for s in g['qlf_uv_visible']}
print('written figure2.png: %d galaxy and %d quasar/AGN papers' % (len(glf), len(qlf)))
