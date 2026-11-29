"""Replot digitized published measurements with independent theoretical predictions."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
ion = root / 'ion'
figures = root.parent / 'paper' / 'figures'
cfg={'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
     'axes.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,
     'xtick.labelsize':8,'ytick.labelsize':8,'xtick.major.size':3,'ytick.major.size':3,
     'xtick.major.width':.65,'ytick.major.width':.65,'legend.fontsize':7.8,
     'axes.edgecolor':'#6b787d','axes.labelcolor':'#223b43','text.color':'#203a44'}
plt.rcParams.update(cfg)

def title(axis, label):
    axis.set_title(label, loc='left', fontweight='bold', pad=6)


phonons = np.genfromtxt(ion / 'inputs/fig2_all_phonons.csv', delimiter=',', names=True)
spin = np.genfromtxt(ion / 'inputs/fig2_pair_check.csv', delimiter=',', names=True)
curves = np.genfromtxt(ion / 'inputs/ion_noise_model_curves.csv', delimiter=',', names=True)
with (ion / 'inputs/cheng_figure2.csv').open() as stream:
    pump_off = [row for row in csv.DictReader(stream) if row['series'] == 'n_off']

indices = np.searchsorted(phonons['t_ms'], spin['t_ms'])
if not np.allclose(phonons['t_ms'][indices], spin['t_ms'], rtol=0, atol=1e-8):
    raise ValueError('Recoverable spin readings must match the motion sampling times.')
excitation = (spin['Pe_min_from_raster'] + spin['Pe_max_from_raster']) / 2
spin_errors = spin['sum_of_plotted_halfbars_min'] - phonons['halfbar'][indices]

fig = plt.figure(figsize=(7.17, 2.82))
grid = fig.add_gridspec(2, 2, width_ratios=(1.38, 1), wspace=.36, hspace=.16,
                        left=.085, right=.989, bottom=.25, top=.87)
motion_axis = fig.add_subplot(grid[0, 0])
spin_axis = fig.add_subplot(grid[1, 0], sharex=motion_axis)
joint_axis = fig.add_subplot(grid[:, 1])
title(motion_axis, 'a   Time evolution of spin and motion')
title(joint_axis, 'b   Spin-resolved occupations')

for axis, quantity, ylabel, ymax in [
    (motion_axis, 'n', r'Mean $\bar n$', 1.27),
    (spin_axis, 'Pe', r'$P_e$', 1.08),
]:
    axis.plot(curves['t_ms'], curves['white_' + quantity], ls=(0, (3, 2)),
              lw=1.1, color='#747c80', label='White dephasing')
    axis.plot(curves['t_ms'], curves['slow_' + quantity],
              lw=1.45, color='#234f76', label='Slow detuning')
    axis.set(xlim=(-.035, 2.045), ylim=(-.13, ymax), ylabel=ylabel)
    axis.set_yticks([0, .5, 1], labels=['0', '.5', '1'])
    axis.grid(axis='y', color='#d8e1e3', lw=.5)
    axis.set_axisbelow(True)

error_style = dict(capsize=1.4, elinewidth=.7, markeredgewidth=.65, zorder=4)
pump_on_markers = motion_axis.errorbar(phonons['t_ms'], phonons['value'], yerr=phonons['halfbar'],
                                      fmt='o', color='#ab512a', ms=2.9, label='Pump on', **error_style)
pump_off_markers = motion_axis.errorbar([float(row['t_ms']) for row in pump_off],
                                        [float(row['value']) for row in pump_off],
                                        yerr=[float(row['halfbar']) for row in pump_off],
                                        fmt='s', color='#697f84', mfc='white', ms=2.5,
                                        label='Pump off', **error_style)
spin_axis.errorbar(spin['t_ms'], excitation, yerr=spin_errors, fmt='o', ms=3.1,
                   color='#ab512a', **error_style)
motion_axis.tick_params(axis='x', labelbottom=False, length=0)
spin_axis.set_xticks([0, .5, 1, 1.5, 2], labels=['0', '0.5', '1', '1.5', '2'])
spin_axis.set_xlabel('Evolution time (ms)', labelpad=2)

with (ion / 'cheng_checks/cheng_s1.csv').open() as stream:
    joint = {row['state']: row for row in csv.DictReader(stream)}
states = ['g0', 'e1', 'g1', 'e0', 'g2', 'e2']
populations = [float(joint[state]['population']) for state in states]
halfwidths = [float(joint[state]['plotted_halfbar']) for state in states]
joint_axis.bar(range(6), populations, width=.60, color=['#4f7a87', '#bf6a3d'] + ['#a9b7bc'] * 4, zorder=2)
joint_axis.errorbar(range(6), populations, yerr=halfwidths, fmt='none', ecolor='#263b46',
                    capsize=2.5, lw=.85, zorder=3)
joint_axis.set(xticks=range(6), xticklabels=[r'$|%s,%s\rangle$' % tuple(state) for state in states],
               ylabel='Joint probability', ylim=(-.02, .88))
joint_axis.tick_params(axis='x', labelsize=7.2)
joint_axis.grid(axis='y', lw=.5, color='#d8e1e3')
joint_axis.set_axisbelow(True)
fig.legend([pump_on_markers, pump_off_markers, motion_axis.lines[1], motion_axis.lines[0]],
           ['Pump on', 'Pump off', 'Slow detuning', 'White dephasing'],
           loc='lower left', bbox_to_anchor=(.068, .002), ncol=4, columnspacing=1.1,
           frameon=False, handlelength=1.55, handletextpad=.35)
fig.savefig(figures / 'ion.pdf')
fig.savefig(figures / 'ion.png', dpi=230)
plt.close(fig)

lu=np.load(root / 'circuits/microwave/cavity_route_maps.npz')
x,y=lu['x'],lu['y']; idx=np.argmin(abs(x-4790.33))
assert lu['held'][idx]
fig,axes=plt.subplots(1,2,figsize=(7.17,2.16),gridspec_kw={'wspace':.44})
fig.subplots_adjust(left=.094,right=.987,bottom=.30,top=.85)
title(axes[0],'a   Measured transmission')
im=axes[0].pcolormesh(x/1000,y/1000,lu['data'].T,shading='nearest',cmap='viridis',rasterized=True)
axes[0].axvline(x[idx]/1000,color='white',linestyle='--',lw=1.)
axes[0].set(xlabel='Flux-pump frequency (GHz)',ylabel='Probe frequency (GHz)')
axes[0].ticklabel_format(useOffset=False)
cb=fig.colorbar(im,ax=axes[0],pad=.025,aspect=16);cb.ax.tick_params(labelsize=6);cb.set_ticks([.25,.45,.65]);cb.ax.set_title('Norm.',fontsize=6,pad=3)
title(axes[1],f'b   Withheld slice at {x[idx]/1000:.5f} GHz')
axes[1].scatter(y/1000,lu['data'][idx],marker='o',s=7.5,color='#5a6971',edgecolor='none',label='Measured',zorder=2)
axes[1].plot(y/1000,lu['direct_refit'][idx],color='#007886',lw=2.4,label='Direct pair')
axes[1].plot(y/1000,lu['cavity_refit'][idx],color='#c56a32',ls=(0,(3.2,2.2)),lw=1.45,label='Cavity pair + exchange')
axes[1].set(xlabel='Probe frequency (GHz)',ylabel='Normalized transmission')
axes[1].ticklabel_format(useOffset=False);axes[1].grid(axis='y',lw=.5,color='#d8e1e3')
handles,labels=axes[1].get_legend_handles_labels()
fig.legend(handles,labels,loc='lower center',bbox_to_anchor=(.775,.000),ncol=3,columnspacing=.65,
           frameon=False,handlelength=1.25,handletextpad=.3,fontsize=7)
fig.savefig(figures / 'circuit.pdf',dpi=185)
fig.savefig(figures / 'circuit.png',dpi=230)
plt.close(fig)
