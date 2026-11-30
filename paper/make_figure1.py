"""Make paper/figure1.png (Figure 1 of the paper): four of astrodatapy's quantities, every dataset converted by
the package to one Hubble parameter and, for stellar masses, one IMF.

Usage: python make_figure1.py        (needs astrodatapy and matplotlib; writes figure1.png next to this script)
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astrodatapy.number_density import number_density
from astrodatapy.correlation import correlation
from astrodatapy.evolution import evolution

H = 0.6751            # Planck 2015
IMF = 'Chabrier'
np.seterr(divide='ignore', invalid='ignore')   # lower bounds of 0 (consistent with no objects) give infinite log errors
plt.rcParams.update({'font.size': 9})
fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.2))
markers = ['o', 's', '^', 'v', 'D', 'p', 'h', '<', '>', '*', 'P', 'X', 'd', 'H', '8']
colors = plt.cm.tab20(np.linspace(0, 1, 20))


def style(n):
    return colors[(2 * n) % 20 + (n // 10) % 2], markers[n % len(markers)]


def number_density_panel(ax, feature, z, xlabel, ylabel, **kw):
    """Measurements as points (arrows for upper limits), parametric fits as lines with their bands."""
    obs = number_density(feature=feature, z_target=z, h=H, quiet=True, **kw)
    n = 0
    for name, row in obs.target_observation.iterrows():
        d = row['Data']
        c, m = style(n)
        n += 1
        if row['DataType'] != 'data':
            ax.plot(d[:, 0], np.log10(d[:, 1]), color=c, lw=1.2)
            ax.fill_between(d[:, 0], np.log10(d[:, 3]), np.log10(d[:, 2]), color=c, alpha=0.25, lw=0)
            continue
        ul = row['ULimit']
        ax.errorbar(d[~ul, 0], np.log10(d[~ul, 1]), yerr=[np.log10(d[~ul, 1] / d[~ul, 3]), np.log10(d[~ul, 2] / d[~ul, 1])],
                    fmt=m, color=c, ms=3, mfc='white', elinewidth=0.6, capsize=0, lw=0)
        if ul.any():
            ax.errorbar(d[ul, 0], np.log10(d[ul, 1]), yerr=0.3, uplims=True, fmt=m, color=c, ms=3, mfc='white', elinewidth=0.6)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title('%s, z = %g: %d datasets' % (feature, z, n), fontsize=9)


# (a) galaxy stellar mass function at z = 0, on a Chabrier IMF
number_density_panel(axes[0, 0], 'GSMF', 0.0, r'$\log_{10}(M_*/{\rm M}_\odot)$ (Chabrier IMF)',
                     r'$\log_{10}(\Phi/{\rm Mpc^{-3}\,dex^{-1}})$', IMF_out=IMF)
axes[0, 0].set_xlim(7.5, 12.3); axes[0, 0].set_ylim(-6, -0.5)

# (b) black hole mass function at z = 0
number_density_panel(axes[0, 1], 'BHMF', 0.0, r'$\log_{10}(M_{\rm BH}/{\rm M}_\odot)$',
                     r'$\log_{10}(\Phi/{\rm Mpc^{-3}\,dex^{-1}})$')
axes[0, 1].set_xlim(5.5, 10.5); axes[0, 1].set_ylim(-7, -1)

# (c) black hole - bulge mass relation, bulge masses on a Chabrier IMF
ax = axes[1, 0]
obs = correlation(feature='Magorrian', z_target=0.0, h=H, quiet=True, IMF_out=IMF)
n = 0
for name, row in obs.target_observation.iterrows():
    d = np.log10(np.asarray(row['Data'], dtype=float))
    c, m = style(n)
    n += 1
    if len(d) > 300:   # large samples as small dots
        ax.plot(d[:, 0], d[:, 3], '.', color=c, ms=1.5, alpha=0.5)
        continue
    ax.errorbar(d[:, 0], d[:, 3], xerr=[d[:, 0] - d[:, 2], d[:, 1] - d[:, 0]], yerr=[d[:, 3] - d[:, 5], d[:, 4] - d[:, 3]],
                fmt=m, color=c, ms=3, mfc='white', elinewidth=0.5, capsize=0, lw=0, alpha=0.8)
ax.set_xlim(8, 12.5); ax.set_ylim(4, 10.8)
ax.set_xlabel(r'$\log_{10}(M_{\rm bulge}/{\rm M}_\odot)$ (Chabrier IMF)')
ax.set_ylabel(r'$\log_{10}(M_{\rm BH}/{\rm M}_\odot)$')
ax.set_title('Magorrian relation: %d datasets' % n, fontsize=9)

# (d) volume-averaged neutral hydrogen fraction of the IGM against redshift
ax = axes[1, 1]
obs = evolution('IGM_xHI', quiet=True, h=H)
n_obs = n_sim = 0
for name, row in obs.target_observation.iterrows():
    z, zhi, zlo, y, yhi, ylo = row['Data'].T
    if row['DataType'] == 'data_sim':
        ax.plot(z, y, color='0.6', lw=0.6, zorder=1)
        n_sim += 1
        continue
    lim = row['ULimit'] | row['LLimit']
    c, m = style(n_obs)
    ax.errorbar(z[~lim], y[~lim], xerr=[z[~lim] - zlo[~lim], zhi[~lim] - z[~lim]],
                yerr=[np.abs(y[~lim] - ylo[~lim]), np.abs(yhi[~lim] - y[~lim])],
                fmt=m, color=c, ms=3, mfc='white', elinewidth=0.6, lw=0, zorder=3)
    for flag, kw in ((row['ULimit'], dict(uplims=True)), (row['LLimit'], dict(lolims=True))):
        if flag.any():
            ax.errorbar(z[flag], y[flag], yerr=0.4 * y[flag], fmt=m, color=c, ms=3, mfc='white', elinewidth=0.6, zorder=3, **kw)
    n_obs += 1
ax.set_yscale('log')
ax.set_xlim(1.5, 14); ax.set_ylim(1e-6, 1.5)
ax.set_xlabel('redshift')
ax.set_ylabel(r'$\overline{x}_{\rm HI}$')
ax.set_title('IGM_xHI: %d observations, %d simulations (grey)' % (n_obs, n_sim), fontsize=9)

for ax, lab, x, ha in zip(axes.flat, 'abcd', (0.97, 0.97, 0.03, 0.03), ('right', 'right', 'left', 'left')):
    ax.text(x, 0.95, '(%s)' % lab, transform=ax.transAxes, va='top', ha=ha)   # in an empty corner of each panel
fig.tight_layout()
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figure1.png'), dpi=200)
print('written figure1.png')
