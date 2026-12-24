"""Fig. 1 - sampling map for the 84-duck panel.
Indonesian points = actual sampling sites (this study).
Public samples = province/region centroid from BioSample metadata; when no location was given,
the country centroid or the breed's region of origin is used (marked with an open symbol).
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})

REG = {  # region colour (colour-blind safe, Okabe-Ito based)
    'Indonesia': '#D55E00', 'Mainland SE Asia': '#009E73', 'South Asia': '#E69F00',
    'China & Taiwan': '#0072B2', 'Wild reference': '#7F7F7F'}

# (label, lon, lat, n, region, exact_location)
SITES = [
    ('Vietnam (Lang Son)', 106.76, 21.85, 3, 'Mainland SE Asia', True),
    ('Vietnam (Nghe An)', 104.92, 19.23, 2, 'Mainland SE Asia', True),
    ('Cambodia (Oddar Meanchey)', 103.50, 14.16, 1, 'Mainland SE Asia', True),
    ('Cambodia (Kampot)', 104.18, 10.61, 2, 'Mainland SE Asia', True),
    ('Pakistan (Punjab)', 72.30, 30.80, 3, 'South Asia', True),
    ('Pakistan (Khyber Pakhtunkhwa)', 71.60, 34.00, 2, 'South Asia', True),
    ('Bangladesh', 90.40, 23.70, 2, 'South Asia', False),
    ('Brown Tsaiya (Taiwan)', 120.95, 23.70, 5, 'China & Taiwan', False),
    ('Jinding, Shanma (Fujian)', 118.30, 25.90, 4, 'China & Taiwan', True),
    ('Guangxi local breeds', 108.80, 23.80, 5, 'China & Taiwan', True),
    ('Shaoxing (Zhejiang)', 120.58, 30.00, 5, 'China & Taiwan', False),
    ('Pekin, Cherry Valley', 116.40, 39.90, 10, 'China & Taiwan', False),
]
INDO = [  # breed, lon, lat, n, marker
    # coordinates = district (kecamatan) centre: Pelaihari bamwor.com; Rajapolah latitude.to;
    # Blega gps-latitude-longitude.com; Tanah Merah NGA GEOnet Names Server
    ('Alabio, Mojosari, PMP Agrinak\nBPTU-HPT Pelaihari, S. Kalimantan', 114.7788, -3.7987, 13, 'o'),
    ('Cihateup\nRajapolah, W. Java', 108.1896, -7.2210, 5, 's'),
    ('Debung\nBlega, Madura', 113.0369, -7.1209, 5, '^'),
    ('Patemon\nTanah Merah, Madura', 112.8694, -7.0722, 5, 'D'),
]


def size(n):
    return 25 + 14 * n


fig = plt.figure(figsize=(7.2, 5.6))
ax = fig.add_axes([0.02, 0.08, 0.96, 0.90])
m = Basemap(projection='merc', llcrnrlon=64, urcrnrlon=128, llcrnrlat=-11, urcrnrlat=43,
            resolution='l', ax=ax)
m.etopo(scale=0.6, alpha=0.35)
m.drawcoastlines(linewidth=0.35, color='#555')
m.drawcountries(linewidth=0.3, color='#777')
m.drawparallels(range(-10, 45, 10), labels=[1, 0, 0, 0], linewidth=0.2, dashes=[2, 3], fontsize=7)
m.drawmeridians(range(70, 130, 10), labels=[0, 0, 0, 1], linewidth=0.2, dashes=[2, 3], fontsize=7)

for lab, lon, lat, n, reg, exact in SITES:
    x, y = m(lon, lat)
    ax.scatter(x, y, s=size(n), c=REG[reg] if exact else 'white', edgecolors=REG[reg],
               linewidths=1.4, zorder=5)
# one label per country/breed group, placed by hand to avoid overlaps (offset in points, ha)
LABELS = [
    ('Pakistan (5)', 72.0, 32.3, (14, 0), 'left'),
    ('Bangladesh (2)', 90.4, 23.7, (0, -14), 'center'),
    ('Vietnam (5)', 105.8, 20.6, (12, 0), 'left'),
    ('Cambodia (3)', 104.6, 12.4, (14, -4), 'left'),
    ('Guangxi local breeds (5)', 108.8, 23.8, (-10, 8), 'right'),
    ('Brown Tsaiya,\nTaiwan (5)', 120.95, 23.7, (4, -22), 'center'),
    ('Jinding, Shanma, Fujian (4)', 118.3, 25.9, (-10, 4), 'right'),
    ('Shaoxing, Zhejiang (5)', 120.58, 30.0, (-10, 0), 'right'),
    ('Pekin, Cherry Valley (10)', 116.4, 39.9, (-12, 0), 'right'),
]
for lab, lon, lat, off, ha in LABELS:
    x, y = m(lon, lat)
    ax.annotate(lab, (x, y), xytext=off, textcoords='offset points', fontsize=6.6, color='#111',
                ha=ha, va='center', zorder=6,
                bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.75))

# Indonesia box on the main map
bx, by = m([106.5, 116.5, 116.5, 106.5, 106.5], [-8.6, -8.6, -2.5, -2.5, -8.6])
ax.plot(bx, by, color=REG['Indonesia'], lw=1.1, zorder=6)
x, y = m(111.5, -9.0)
ax.text(x, y, 'Indonesia, this study (28)', color=REG['Indonesia'], fontsize=7.5,
        fontweight='bold', ha='center', va='top', zorder=6,
        bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.8))

# inset: Indonesian sampling sites
fig.canvas.draw()
p = ax.get_position()
ins = fig.add_axes([p.x0 + 0.006, p.y0 + 0.008, 0.40, 0.31])
mi = Basemap(projection='merc', llcrnrlon=106.5, urcrnrlon=116.5, llcrnrlat=-8.6, urcrnrlat=-2.5,
             resolution='i', ax=ins)
mi.fillcontinents(color='#EFE9DC', lake_color='#DCEBF5')
mi.drawmapboundary(fill_color='#DCEBF5', color=REG['Indonesia'], linewidth=1.1)
mi.drawcoastlines(linewidth=0.4, color='#555')
offs = {'o': (-14, 0), 's': (0, 26), '^': (19, -11), 'D': (-6, 33)}
import matplotlib.transforms as mtrans
# Debung and Patemon are 18 km apart: draw their symbols slightly displaced (points), with a short
# leader line to a small dot at the true site; coordinates in the labels stay the true ones.
nudge = {'^': (6, -3), 'D': (-6, 5)}
for lab, lon, lat, n, mk in INDO:
    x, y = mi(lon, lat)
    dx, dy = nudge.get(mk, (0, 0))
    tr = ins.transData + mtrans.ScaledTranslation(dx / 72, dy / 72, fig.dpi_scale_trans)
    if mk in nudge:
        ins.plot([x, x], [y, y], 'o', ms=1.0, color='k', zorder=6)
        ins.annotate('', (x, y), xytext=(dx, dy), textcoords='offset points',
                     arrowprops=dict(arrowstyle='-', lw=0.5, color='k', shrinkA=0, shrinkB=0), zorder=4)
    ins.scatter(x, y, s=size(n), marker=mk, c=REG['Indonesia'], edgecolors='k', linewidths=0.5, zorder=5,
                transform=tr)
    ha = {'o': 'right', 's': 'center', '^': 'left', 'D': 'center'}[mk]
    ns = f'{abs(lat):.2f}\u00b0S, {lon:.2f}\u00b0E'
    ins.annotate(f'{lab} ({n})\n{ns}', (x, y), xytext=offs[mk], textcoords='offset points', fontsize=5.8,
                 color='#222', zorder=6, ha=ha, va='center',
                 bbox=dict(boxstyle='round,pad=0.18', fc='white', ec='none', alpha=0.85))
for name, lon, lat in [('Kalimantan', 112.6, -2.95), ('Java', 109.6, -7.55),
                       ('Java Sea', 110.6, -4.9)]:
    x, y = mi(lon, lat)
    ins.text(x, y, name, fontsize=6, style='italic', color='#666' if name != 'Java Sea' else '#3a6f99',
             ha='center')

# connector lines between the Indonesia box and the inset
from matplotlib.patches import ConnectionPatch
for (lon, lat), (ix, iy) in [((106.5, -2.5), (1, 1)), ((106.5, -8.6), (1, 0))]:
    xa, ya = m(lon, lat)
    con = ConnectionPatch(xyA=(xa, ya), coordsA=ax.transData, xyB=(ix, iy), coordsB=ins.transAxes,
                          color=REG['Indonesia'], lw=0.7, ls='--', alpha=0.8)
    fig.add_artist(con)

# legend
h = [plt.Line2D([], [], marker='o', ls='', mfc=c, mec=c, ms=6, label=r) for r, c in REG.items()
     if r != 'Wild reference']
h.append(plt.Line2D([], [], marker='o', ls='', mfc='white', mec='#444', ms=6,
                    label='Location not reported\n(country or breed origin)'))
ax.legend(handles=h, loc='upper left', fontsize=6.5, frameon=True, framealpha=0.9, borderpad=0.6)
fig.text(0.5, 0.012, 'Numbers in brackets = birds analysed (total n = 82); symbol size proportional to n.\nNot mapped: wild mallard (n = 5) '
         'and spot-billed duck (n = 5) from China, location not reported.', ha='center', fontsize=6.3, color='#444')
fig.savefig('Fig1_sampling_map.png', dpi=600)
fig.savefig('Fig1_sampling_map.pdf', dpi=600)
fig.savefig('Fig1_sampling_map.tif', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
print('ok')
