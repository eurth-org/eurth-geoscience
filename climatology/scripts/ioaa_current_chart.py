"""IOAA current chart of Eurth, checked against the wind-driven circulation (used by Plates 4a, 4b and 4c).

1. The arrows of the chart (ocean_currents.png; red warm, blue cold, black neither) are vectorised: skeleton, the
   arrowhead end gives the direction.
2. Each warm or cold boundary current between 10 and 65 degrees (its north-south stretch) is compared with the Sverdrup flow of the annual wind
   stress of Plate 3b. Along a west coast of a continent (eastern side of a basin) the current follows the interior
   flow of the gyre; along an east coast (western side of a basin) it returns it (western boundary current). Where the
   chart's arrow runs against the gyre, its direction is reversed, and it becomes cold if it now flows toward the
   equator, warm if toward the pole (as on the Earth: Humboldt, Benguela, California currents are cold and flow
   toward the equator on the eastern sides of the subtropical gyres).
3. Outputs: the arrows with their corrected type and direction, masks of warm and cold currents, and the chart redrawn
   with the corrected arrows (ioaa_current_chart.png), which the plates show instead of the original chart.
"""
import numpy as np, cv2
from scipy import ndimage as ndi
from PIL import Image
from skimage.morphology import skeletonize

# labels of the chart (2000 x 1000 pixels, as drawn), with their colour
LAB = {  # labels of the chart (2000 x 1000 pixels, as drawn), with their colour
    'Argic Subpolar': ('neutral', [(833, 53), (298, 144), (1330, 114), (1915, 140)]), 'North Adlantic': ('neutral', [(1328, 168)]),
    'Kataigidon': ('cold', [(1422, 140)]), 'Auraid': ('cold', [(1062, 207)]), 'Kezonai': ('cold', [(838, 300)]),
    'Middle Adlantic': ('neutral', [(1175, 333)]), 'North Oriental': ('neutral', [(75, 298), (1908, 302)]), 'Cashari': ('warm', [(425, 270)]),
    'Monran': ('cold', [(330, 365)]), 'Trebol': ('warm', [(430, 445)]), 'Turtle': ('warm', [(815, 412)]), 'Napu': ('warm', [(1728, 441)]),
    'North Equatorial': ('neutral', [(1195, 477), (1910, 462)]), 'Equatorial Countercurrent': ('neutral', [(990, 497), (1870, 497)]),
    'South Equatorial': ('neutral', [(1150, 516), (1900, 539)]), 'Ailénor': ('warm', [(680, 640)]), 'Tenarua': ('cold', [(1140, 655)]),
    'Wampanoag': ('cold', [(757, 738)]), 'South Oriental': ('neutral', [(115, 696), (1725, 688)]), 'Auriel': ('warm', [(588, 822)]),
    'Antargic Subpolar': ('neutral', [(262, 815), (958, 858), (1685, 848)])}
Re = 6.371e6; OM = 7.292e-5; RA = 1.22; RW = 1025.0; CD = 1.3e-3
# names from the lore that the chart does not carry: a current whose type is reversed near one of these points takes
# the lore name (chart pixels, 2000 x 1000)
LORE = {'Várcheia': ('cold', [(540, 770)])}


def sverdrup(WD, LAND, H, W):
    lat = 90 - (np.arange(H) + 0.5)*180/H; LAT = lat[:, None]*np.ones((1, W))
    sm = lambda F, s: ndi.gaussian_filter(F, s, mode=('nearest', 'wrap'))
    dy = np.pi*Re/H; dx = 2*np.pi*Re/W*np.cos(np.radians(LAT))
    def tau(u, v, s): return RA*CD*s*u, RA*CD*s*v
    tJx, tJy = tau(WD['uj'], WD['vj'], WD['sj']); tUx, tUy = tau(WD['uu'], WD['vu'], WD['su'])
    tx, ty = (tJx + tUx)/2, (tJy + tUy)/2
    cosl = np.cos(np.radians(LAT))
    def ddx(F): return (np.roll(F, -1, 1) - np.roll(F, 1, 1))/(2*dx)
    def ddy(F): G = np.zeros_like(F); G[1:-1] = (F[:-2] - F[2:])/(2*dy); return G
    curl = sm(ddx(ty) - ddy(tx*cosl)/cosl, 10)
    beta = 2*OM*np.cos(np.radians(LAT))/Re
    return curl/(RW*beta)                                                   # meridional Sverdrup transport, m2/s (+ north)


def chart(WD, LAND, H, W, src='ocean_currents.png'):
    lat = 90 - (np.arange(H) + 0.5)*180/H; lon = -180 + (np.arange(W) + 0.5)*360/W
    km = 180.0/H*111.2
    V = sverdrup(WD, LAND, H, W)
    SEA = ~LAND
    C = np.asarray(Image.open(src).convert('RGB')).astype(int)
    C = cv2.resize(C.astype(np.uint8), (W, H), interpolation=cv2.INTER_NEAREST).astype(int)
    r, g, b = C[..., 0], C[..., 1], C[..., 2]
    COL = dict(warm=(r > 190) & (g < 90) & (b < 90), cold=(b > 190) & (r < 90) & (g < 120), neutral=(r < 60) & (g < 60) & (b < 60))
    ARROWS = []; masks = []
    for kind, M in COL.items():
        lab, n = ndi.label(M, structure=np.ones((3, 3)))
        for k, s in enumerate(ndi.find_objects(lab), 1):
            if s is None: continue
            if np.hypot(s[0].stop - s[0].start, s[1].stop - s[1].start) < 45: continue
            m = lab[s] == k
            sk = skeletonize(m)
            ys, xs = np.nonzero(sk)
            if len(ys) < 20: continue
            nb = ndi.convolve(sk.astype(int), np.ones((3, 3), int), mode='constant')
            ends = [(y, x) for y, x in zip(ys, xs) if nb[y, x] == 2]
            if len(ends) < 2: continue
            E = np.array(ends); D = ((E[:, None] - E[None])**2).sum(-1); a, bb = np.unravel_index(np.argmax(D), D.shape)
            e1, e2 = E[a], E[bb]
            def mass(e): y0, x0 = e; return m[max(0, y0-7):y0+8, max(0, x0-7):x0+8].sum()
            head, tail = (e1, e2) if mass(e1) > mass(e2) else (e2, e1)
            hy, hx = head + np.array([s[0].start, s[1].start]); ty_, tx_ = tail + np.array([s[0].start, s[1].start])
            # path ordered from tail to head along the skeleton
            py, px = ys + s[0].start, xs + s[1].start
            order = _walk(sk, tuple(tail), tuple(head))
            if order is not None: py, px = order[:, 0] + s[0].start, order[:, 1] + s[1].start
            full = np.zeros((H, W), bool); full[s] = m
            ARROWS.append(dict(kind=kind, chart_kind=kind, head=[int(hy), int(hx)], tail=[int(ty_), int(tx_)], n=int(len(py)),
                               lat=float(lat[int(np.median(py))]), lon=float(lon[int(np.median(px))]), py=py, px=px, flipped=False))
            masks.append(full)
    # ---- check against the gyres
    # review K3: a long zonal arrow (a drift across a basin) runs with the mean surface wind over it: eastward under the
    # westerlies, westward under the trades and the polar easterlies; one that runs against a wind of 2 m/s or more is
    # reversed (its line is the chart's)
    U = (WD['uj'] + WD['uu'])/2
    for a, full in zip(ARROWS, masks):
        if a['flipped']: continue
        py, px = a['py'], a['px']
        dxk = float(((px[-1] - px[0] + W/2) % W - W/2)*km*np.cos(np.radians(a['lat']))); dyk = float(-(py[-1] - py[0])*km)
        if abs(dxk) < 1500 or abs(dxk) < 2*abs(dyk): continue
        rows = np.clip(py, 0, H - 1); cols = px % W; sea = SEA[rows, cols]
        if sea.sum() < 10: continue
        u = float(U[rows, cols][sea].mean())
        a['u_wind'] = u
        if abs(u) < 2.0 or np.sign(u) == np.sign(dxk): continue
        a['head'], a['tail'] = a['tail'], a['head']; a['py'], a['px'] = a['py'][::-1], a['px'][::-1]; a['flipped'] = True
    for a, full in zip(ARROWS, masks):
        if a['kind'] == 'neutral' or a['flipped'] or not (10 <= abs(a['lat']) <= 65): continue      # review K3: 10-65 (was 15-55)
        py, px = a['py'], a['px']
        # the stretch of the arrow that runs north-south (an arrow can turn along a coast): local direction over ~150 km
        k_ = 8
        ddy = -(py[k_:] - py[:-k_]).astype(float); ddx = ((px[k_:] - px[:-k_] + W/2) % W - W/2)*np.cos(np.radians(lat[np.clip(py[:-k_], 0, H - 1)]))
        mer = np.abs(ddy) > 1.5*np.abs(ddx)
        if mer.sum() < 15: continue
        sel = np.nonzero(mer)[0]
        dyk = float(ddy[sel].sum())*km
        if abs(dyk) < 500: continue                                          # mostly zonal: not a boundary current
        rows = np.clip(py[sel], 0, H - 1); px = px[sel]
        la_m = float(np.mean(lat[rows]))
        if not (10 <= abs(la_m) <= 65): continue
        step = int(round(600/(km*np.cos(np.radians(la_m)))))
        land_e = np.mean([LAND[i, (j + 1 + np.arange(step)) % W].any() for i, j in zip(rows[::5], px[::5])])
        land_w = np.mean([LAND[i, (j - 1 - np.arange(step)) % W].any() for i, j in zip(rows[::5], px[::5])])
        if land_e > 0.5 and land_w < 0.5: side, off = 'eastern', -1               # land to the east: west coast of a continent
        elif land_w > 0.5 and land_e < 0.5: side, off = 'western', 1
        else: continue
        # interior flow 300-1500 km offshore
        a0, a1 = int(300/(km*np.cos(np.radians(la_m)))), int(1500/(km*np.cos(np.radians(la_m))))
        vals = []
        for i, j in zip(rows[::3], px[::3]):
            jj = (j + off*np.arange(a0, a1)) % W
            ok = SEA[i, jj]
            if ok.sum() > 5: vals.append(V[i, jj][ok].mean())
        if len(vals) < 5: continue
        vint = float(np.mean(vals))
        expect = np.sign(vint) if side == 'eastern' else -np.sign(vint)
        a['side'] = side; a['v_interior'] = vint
        if abs(vint) < 1.5 or np.sign(dyk) == expect: continue      # weak gyre flow: the chart is kept
        # reversed by the gyre
        a['head'], a['tail'] = a['tail'], a['head']; a['py'], a['px'] = a['py'][::-1], a['px'][::-1]
        poleward = (-dyk > 0) == (la_m > 0)
        a['kind'] = 'warm' if poleward else 'cold'; a['flipped'] = True
    for a in ARROWS:
        dxk = ((a['head'][1] - a['tail'][1] + W/2) % W - W/2)*km*np.cos(np.radians(a['lat'])); dyk = -(a['head'][0] - a['tail'][0])*km
        a['bearing'] = float((np.degrees(np.arctan2(dxk, dyk)) + 360) % 360)
        a['length_km'] = float(a['n']*km*0.9)
    # names: the nearest chart label of the chart colour (within 130 chart pixels). A reversed arrow takes a lore name
    # if there is one nearby; a reversed arrow of a current whose other arrows keep the chart's direction is unnamed.
    sx, sy = W/2000, H/1000
    for a in ARROWS:
        py, px = a['py'], a['px']; best, bd = None, 1e9
        for nm, (c, pts) in LAB.items():
            if c != a['chart_kind']: continue
            for (lx, ly) in pts:
                d = np.min(np.hypot(px - lx*sx, py - ly*sy))
                if d < bd: best, bd = nm, d
        a['name'] = best if bd < 130*sx else None
    for a in ARROWS:
        if not a['flipped']: continue
        lore = [nm for nm, (c, pts) in LORE.items() if c == a['kind'] and
                min(np.min(np.hypot(a['px'] - lx*sx, a['py'] - ly*sy)) for lx, ly in pts) < 130*sx]
        if lore: a['name'] = lore[0]; a['lore'] = True
        elif any(b is not a and b['name'] == a['name'] and not b['flipped'] for b in ARROWS): a['name'] = None
    warm = np.zeros((H, W), bool); cold = np.zeros((H, W), bool)
    for a, full in zip(ARROWS, masks):
        if a['kind'] == 'warm': warm |= full
        elif a['kind'] == 'cold': cold |= full
    return ARROWS, masks, warm, cold, V


def _walk(sk, start, end):
    """Order the skeleton pixels from start to end (breadth-first search on the 8-neighbourhood)."""
    from collections import deque
    Hh, Ww = sk.shape; prev = {start: None}; q = deque([start])
    while q:
        p = q.popleft()
        if p == end: break
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                n_ = (p[0] + dy, p[1] + dx)
                if (dy or dx) and 0 <= n_[0] < Hh and 0 <= n_[1] < Ww and sk[n_] and n_ not in prev:
                    prev[n_] = p; q.append(n_)
    if end not in prev: return None
    out = []; p = end
    while p is not None: out.append(p); p = prev[p]
    return np.array(out[::-1])


def redraw(ARROWS, masks, H, W, src='ocean_currents.png', dst='ioaa_current_chart.png'):
    """The chart with the reversed arrows erased and drawn again in their new colour and direction (chart resolution)."""
    im = np.asarray(Image.open(src).convert('RGB')).copy()
    h, w = im.shape[:2]; fy, fx = h/H, w/W
    bg = np.array([219, 227, 236], np.uint8)
    COLS = {'warm': (255, 0, 0), 'cold': (0, 0, 255), 'neutral': (0, 0, 0)}
    for a, full in zip(ARROWS, masks):
        if not a['flipped']: continue
        er = cv2.resize(full.astype(np.uint8), (w, h), interpolation=cv2.INTER_NEAREST) > 0
        er = cv2.dilate(er.astype(np.uint8), np.ones((3, 3), np.uint8)) > 0
        land = (im[..., 0] > 200) & (im[..., 1] > 120) & (im[..., 0].astype(int) - im[..., 2] > 40)
        im[er & ~land] = bg
    for a in ARROWS:
        if not a['flipped']: continue
        pts = np.stack([a['px']*fx, a['py']*fy], 1)
        pts = pts[::2] if len(pts) > 40 else pts
        col = COLS[a['kind']]
        cv2.polylines(im, [np.round(pts*8).astype(np.int32)], False, col, 2, cv2.LINE_AA, shift=3)
        # arrowhead
        hd = pts[-1]; bk = pts[max(0, len(pts) - 6)]
        d = hd - bk; d = d/(np.hypot(*d) + 1e-9); nrm = np.array([-d[1], d[0]])
        tri = np.array([hd + d*3, hd - d*9 + nrm*5, hd - d*9 - nrm*5])
        cv2.fillPoly(im, [np.round(tri*8).astype(np.int32)], col, cv2.LINE_AA, shift=3)
    from PIL import ImageDraw, ImageFont
    COLD_PX = lambda A: (A[..., 2] > 190) & (A[..., 0] < 90) & (A[..., 1] < 120)
    WARM_PX = lambda A: (A[..., 0] > 190) & (A[..., 1] < 90) & (A[..., 2] < 90)
    for a in ARROWS:
        if not a['flipped'] or a['kind'] == a['chart_kind'] or a.get('lore') or a['name'] is None or a['name'] not in LAB: continue
        # the chart's own label of a reversed current takes the new colour
        old = WARM_PX if a['chart_kind'] == 'warm' else COLD_PX
        lab, n = ndi.label(old(im), structure=np.ones((3, 3)))
        for lx, ly in LAB[a['name']][1]:
            for k, s_ in enumerate(ndi.find_objects(lab), 1):
                if s_ is None or np.hypot(s_[0].stop - s_[0].start, s_[1].stop - s_[1].start) > 40: continue
                cy, cx = (s_[0].start + s_[0].stop)/2, (s_[1].start + s_[1].stop)/2
                if np.hypot(cx - lx, cy - ly) >= 70: continue
                # the letter and its antialiased edge: coverage from the green channel (0 on the letter, background 227)
                y0, y1, x0, x1 = max(0, s_[0].start - 2), s_[0].stop + 2, max(0, s_[1].start - 2), s_[1].stop + 2
                box = im[y0:y1, x0:x1].astype(float)
                cov = np.clip((227 - box[..., 1])/227, 0, 1)
                isl = (box[..., 0] > 200) & (box[..., 1] > 120) & (box[..., 0] - box[..., 2] > 40)
                cov[isl] = 0
                new_ = bg[None, None]*(1 - cov[..., None]) + np.array(COLS[a['kind']])[None, None]*cov[..., None]
                im[y0:y1, x0:x1] = np.where(cov[..., None] > 0.02, new_, box).astype(np.uint8)
    pil = Image.fromarray(im); dr = ImageDraw.Draw(pil)
    try: ft = ImageFont.truetype('/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf', 22)
    except OSError: ft = ImageFont.load_default()
    for a in ARROWS:
        if not a.get('lore'): continue
        # lore name: written beside the middle of the arrow, on the open-sea side (west of a west coast)
        k = int(len(a['px'])*0.75); x, y = a['px'][k]*fx, a['py'][k]*fy
        tw = dr.textlength(a['name'], font=ft)
        dr.text((x - tw - 10, y - 12), a['name'], font=ft, fill=COLS[a['kind']])
    pil.save(dst)
    return dst
