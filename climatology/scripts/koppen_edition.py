"""A new edition of the Köppen-Geiger Climate Map of Eurth (Map-Archive, Eurth/) from the class grid of record.

    python koppen_edition.py OLD_DATE NEW_DATE "23rd" [YEAR]   (in build/clim, with the old edition's files beside it)

Reads EurthKoppenMap_OLD.psd/.png and EurthKoppen_overlay_OLD.psd/.png (the previous edition), and cls3.npy.
Each class layer (one per class, in the groups A-E) gets the pixels of its class in cls3.npy, in the layer's own colour;
every other layer (relief, ocean, legend) is kept as it is. The colophon's date ("Created on December 19th, ...") is
set to the new day, text and pixels. The composites are the old ones with the changed pixels in their new colour (the
class layers are opaque and nothing but the legend lies above them; the legend box has no class pixels).
Writes EurthKoppenMap_NEW.psd/.png and EurthKoppen_overlay_NEW.psd/.png.
"""
import sys, re
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from psd_tools import PSDImage
from psd_tools.constants import Tag
from psd_tools.psd.engine_data import String as EString
from psd_tools.psd.descriptor import String as DString
from psd_tools.api import numpy_io
import psd_tools
# fifth review Y14: this script writes the pixel channels of the layers itself, which the library does not promise to keep the
# same between versions; it was checked with this one (tools/requirements-ci.txt)
if psd_tools.__version__ != '1.27.0': raise SystemExit('koppen_edition: made for psd-tools 1.27.0, this is ' + psd_tools.__version__)

OLD, NEW, DAY = sys.argv[1], sys.argv[2], sys.argv[3]
YEAR = sys.argv[4] if len(sys.argv) > 4 else None             # the colophon's year, if it is to change
C = ['Af', 'Am', 'Aw', 'BWh', 'BSh', 'BWk', 'BSk', 'Cfa', 'Cfb', 'Cfc', 'Csa', 'Csb', 'Csc', 'Cwa', 'Cwb', 'Cwc', 'Dfa', 'Dfb',
     'Dfc', 'Dfd', 'Dsa', 'Dsb', 'Dsc', 'Dsd', 'Dwa', 'Dwb', 'Dwc', 'Dwd', 'ET', 'EF']
K = np.load('cls3.npy').astype(np.int16)


def set_pixels(layer, rgba, box):
    """Replace a pixel layer's channels with rgba (h x w x 4, uint8) placed at box = (left, top, right, bottom)."""
    rec = layer._record; chans = layer._channels
    l, t, r, b = box
    rec.left, rec.top, rec.right, rec.bottom = l, t, r, b
    w, h = r - l, b - t
    for i, ci in enumerate(rec.channel_info):
        idx = {-1: 3, 0: 0, 1: 1, 2: 2}.get(ci.id)
        if idx is None: continue
        data = rgba[..., idx].tobytes() if w > 0 and h > 0 else b''
        chans[i].set_data(data, max(w, 0), max(h, 0), 8, 1)
        ci.length = len(chans[i].data) + 2


def classes(p):
    """Write the class grid into the class layers; returns the colour of each class."""
    col = {}
    for g in p:
        if not (g.is_group() and re.match(r'^[A-E] - ', g.name)): continue
        for l in g:
            code = l.name.split(' - ')[0].replace('Aw-As', 'Aw'); i = C.index(code)
            a = l.numpy()
            if a is not None and a.shape[0] > 0:
                x0, y0, x1, y1 = l.bbox; al = a[..., -1] > 0.5
                if al.any(): col[i] = np.round(a[al][0, :3]*255).astype(np.uint8)
            m = K == i
            if i not in col:
                if m.any(): raise SystemExit(f'{code}: no colour in the old layer')
                continue
            ys, xs = np.nonzero(m)
            if len(ys) == 0:
                set_pixels(l, np.zeros((1, 1, 4), np.uint8), (0, 0, 1, 1)); continue
            t, b, lf, r = ys.min(), ys.max() + 1, xs.min(), xs.max() + 1
            sub = m[t:b, lf:r]; rgba = np.zeros(sub.shape + (4,), np.uint8)
            rgba[sub, :3] = col[i]; rgba[sub, 3] = 255
            set_pixels(l, rgba, (int(lf), int(t), int(r), int(b)))
    return col


def patch(comp, col, old):
    """The composite with each changed pixel in its new class colour."""
    ch = (K != old) & (K >= 0)
    out = comp.copy()
    for i, c in col.items():
        m = ch & (K == i)
        out[m, :3] = c
        if out.shape[-1] == 4: out[m, 3] = 255
    return out, int(ch.sum())


def save(p, comp, name):
    p._update_preview = lambda: None
    rgb = comp[..., :3].astype(np.float32)/255.
    alpha = (comp[..., 3:].astype(np.float32)/255.) if comp.shape[-1] == 4 else np.ones(comp.shape[:2] + (1,), np.float32)
    p._record.image_data.set_data(numpy_io.encode_image_data(p, rgb, alpha), p._record.header)
    p.save(name + '.psd'); Image.fromarray(comp).save(name + '.png')


# the old grid, read back from the old map's class layers
def old_grid(p):
    G = np.full(K.shape, -1, np.int16)
    for g in p:
        if not (g.is_group() and re.match(r'^[A-E] - ', g.name)): continue
        for l in g:
            code = l.name.split(' - ')[0].replace('Aw-As', 'Aw'); a = l.numpy()
            if a is None or a.shape[0] == 0: continue
            x0, y0, x1, y1 = l.bbox; G[y0:y1, x0:x1][a[..., -1] > 0.5] = C.index(code)
    return G


for kind, name_old, name_new in (('map', f'EurthKoppenMap_{OLD}', f'EurthKoppenMap_{NEW}'),
                                  ('overlay', f'EurthKoppen_overlay_{OLD}', f'EurthKoppen_overlay_{NEW}')):
    p = PSDImage.open(name_old + '.psd')
    old = old_grid(p)
    comp = np.array(Image.open(name_old + '.png'))
    col = classes(p)
    comp, n = patch(comp, col, old)
    if kind == 'map':                                                      # the colophon's date
        c = [l for l in p.descendants() if l.name == 'Colophon' and l.kind == 'type'][0]
        blk = c._record.tagged_blocks[Tag.TYPE_TOOL_OBJECT_SETTING].data
        td = blk.text_data; e = td[b'EngineData'].value['EngineDict']
        txt = e['Editor']['Text'].value
        m_ = re.search(r'December (\d+(st|nd|rd|th)), (\d{4})\.', txt); assert m_, txt
        yr = YEAR or m_.group(3)
        new = txt.replace(m_.group(0), f'December {DAY}, {yr}.', 1); assert len(new) == len(txt), 'the style runs keep their lengths'
        e['Editor']['Text'] = EString(new); td[b'Txt '] = DString(new.rstrip('\r'))
        im = c.topil().convert('RGBA'); A = np.array(im); W_, H_ = im.size
        ft = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf', 13.75)
        A[17:34, 139:] = 0
        lay = Image.fromarray(A); d = ImageDraw.Draw(lay); asc = ft.getmetrics()[0]
        d.text((140, 30 - asc), f'{DAY}, {yr}.', font=ft, fill=(0, 0, 0, 255))
        B = np.array(lay)
        rec = c._record; chans = c._channels
        for i, ci in enumerate(rec.channel_info):
            idx = {-1: 3, 0: 0, 1: 1, 2: 2}[ci.id]
            chans[i].set_data(B[..., idx].tobytes(), W_, H_, 8, 1); ci.length = len(chans[i].data) + 2
        x0, y0 = c.offset
        o = A0 = np.array(im).astype(np.float32); nn = B.astype(np.float32)
        reg = comp[y0:y0 + H_, x0:x0 + W_, :3].astype(np.float32)
        under = (reg - o[..., :3]*(o[..., 3:]/255.))/np.clip(1 - o[..., 3:]/255., 1e-3, 1)
        under = np.where(o[..., 3:] > 250, 255.0, under)
        reg = nn[..., :3]*(nn[..., 3:]/255.) + under*(1 - nn[..., 3:]/255.)
        comp[y0:y0 + H_, x0:x0 + W_, :3] = np.clip(reg + 0.5, 0, 255).astype(np.uint8)
        print('colophon:', repr(new))
        # fourth review X10 (AGENTS.md rule 6): the credit line as the rule writes it, under the Creative Commons icons, in
        # the colophon's lettering, drawn into the legend frame's layer (two lines: the column is 270 px wide)
        fr = [l for l in p.descendants() if l.name == 'Legend frame' and l.kind == 'pixel'][0]
        fim = fr.topil().convert('RGBA'); FA = np.array(fim); fx0, fy0 = fr.offset
        lay = Image.fromarray(FA); d = ImageDraw.Draw(lay)
        done = (FA[3876 - fy0:3876 - fy0 + 34, 1895 - fx0:2165 - fx0, :3].max(-1) < 100).any()     # already there since the edition of 24 December: drawn twice it would be bolder
        for k_, line in enumerate(() if done else ('Map © Vogels & Ionio (Ulisse Wolf),', 'CC BY-NC-ND 4.0')):
            d.text((1895 - fx0, 3876 + 19*k_ - fy0), line, font=ft, fill=(0, 0, 0, 255))
        FB = np.array(lay)
        for i, ci in enumerate(fr._record.channel_info):
            idx = {-1: 3, 0: 0, 1: 1, 2: 2}[ci.id]
            fr._channels[i].set_data(FB[..., idx].tobytes(), fim.size[0], fim.size[1], 8, 1); ci.length = len(fr._channels[i].data) + 2
        reg = comp[fy0:fy0 + fim.size[1], fx0:fx0 + fim.size[0], :3].astype(np.float32)
        chg = (FB != FA).any(-1)[..., None]
        reg = np.where(chg, FB[..., :3]*(FB[..., 3:]/255.) + reg*(1 - FB[..., 3:]/255.), reg)
        comp[fy0:fy0 + fim.size[1], fx0:fx0 + fim.size[0], :3] = np.clip(reg + 0.5, 0, 255).astype(np.uint8)
    save(p, comp, name_new)
    print(kind, name_new, 'changed pixels', n)
