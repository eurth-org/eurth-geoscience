# A fresh build (an empty build/ folder, as on a GitHub runner) needs nations.npy before oil_model.py makes it: the
# Koppen revision and the climate plates read it, while oil_model.py reads the geology, which reads the ice of the last
# glacial maximum (Plate 11), which reads nations.npy. This script breaks the loop: if nations.npy is missing, it makes it
# from the same code as oil_model.py (the GeoJSON of the interactive map, plus 370 km offshore), on the geology of
# geo_model.py run without the glacial deposits (they do not change land, ice or lakes, which are all the raster reads).
# oil_model.py writes it again later in the build; the runner compares the two (nations_bootstrap.npy is kept).
import os, json, numpy as np
if os.path.exists('nations.npy') and os.path.getmtime('nations.npy')>=max(os.path.getmtime(f) for f in ('nations.geojson','oil_model.py','territories.json')): raise SystemExit(0)   # F144: made again when the borders or their rules are newer
g=open('geo_model.py').read().split("np.save('geounits.npy'")[0]
g=g.replace("_LG=cv2.resize(np.load('clim/ioaa_lgm.npz')['ice'].astype(np.uint8),(W,H),interpolation=cv2.INTER_NEAREST)>0",
            "_LG=np.zeros((H,W),bool)")
exec(g)
o=open('oil_model.py').read()
a=o.index('# ---------------------------------------------------------------- nations, with their offshore areas')
b=o.index('\n',o.index('NATW=np.where('))
from scipy import ndimage as ndi
u=lambda *c:np.isin(U,[UI[k] for k in c])
LANDF=LAND&~ICE&~u('ICE','LK'); OC=~(LAND|ICE)&~u('LK')
exec(o[a:b])
np.save('nations.npy',NAT); np.save('nations_bootstrap.npy',NAT)
json.dump(dict(names=NATN,note='index k in nations.npy is names[k-1]; land plus 370 km offshore zones'),open('nations_oil.json','w'))
print('nations_bootstrap: nations.npy made,', len(NATN), 'nations')
