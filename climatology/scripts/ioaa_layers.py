"""Layer export for the IOAA plates: renders groups of matplotlib artists one at a time on a transparent
background, so that build_ioaa_psd.py can stack them into a layered PSD.

tag(name, *artists)  puts artists (or lists, ContourSets, axes) in a named layer
mark(name, fig)      puts every artist of the figure not yet in a layer into `name`
export(fig, outdir)  writes outdir/<name>.png for every layer
"""
import os
import matplotlib.pyplot as plt
from matplotlib.axes import Axes

LAYERS = {}          # name -> list of leaf artists
_OWNER = {}          # id(artist) -> name


def _leaves(fig):
    out = list(fig.texts) + list(fig.lines) + list(fig.patches) + list(fig.artists) + list(fig.images)
    for ax in fig.axes:
        out += [c for c in ax.get_children()]
    return out


def _flat(a):
    if a is None:
        return []
    if isinstance(a, (list, tuple)):
        return [x for y in a for x in _flat(y)]
    if isinstance(a, Axes):
        return list(a.get_children())
    return [a]


def tag(name, *artists):
    L = LAYERS.setdefault(name, [])
    for a in _flat(list(artists)):
        if id(a) not in _OWNER:
            _OWNER[id(a)] = name; L.append(a)


def mark(name, fig):
    tag(name, [a for a in _leaves(fig) if id(a) not in _OWNER])


def export(fig, outdir, dpi=200, size=None):
    os.makedirs(outdir, exist_ok=True)
    leaves = _leaves(fig)
    for a in leaves:
        if id(a) not in _OWNER:
            tag('misc', a)
    vis0 = {id(a): a.get_visible() for a in leaves}
    for name, arts in LAYERS.items():
        keep = {id(a) for a in arts}
        for a in leaves:
            a.set_visible(vis0[id(a)] and id(a) in keep)
        fig.savefig(f'{outdir}/{name}.png', dpi=dpi, transparent=True)
    for a in leaves:
        a.set_visible(vis0[id(a)])
    LAYERS.clear(); _OWNER.clear()
