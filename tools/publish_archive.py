"""Copy the rebuilt sheets, overlays and PSDs into a clone of eurth-org/Map-Archive.

    python tools/publish_archive.py BUILD MAP_ARCHIVE [--png-only]

--png-only leaves the PSD folders alone (a build made without the PSDs).

Every file of MAP_ARCHIVE/IGS|IOAA/Map|Overlay|PSD is looked for, by name, in BUILD and BUILD/clim; a file found there
that differs is copied over it (and checked byte for byte after the copy). New maps, whose names are not yet in the
archive, are not added: a new map gets its README row and badge count by hand, as AGENTS.md says. The Eurth/ folder
(the Köppen-Geiger Climate Map editions, made by climatology/scripts/koppen_edition.py) is left alone.
Prints what was copied and which archive files this build did not make.
"""
import filecmp, os, shutil, sys

build, arch = sys.argv[1], sys.argv[2]
SUBS = ('Map', 'Overlay') if '--png-only' in sys.argv else ('Map', 'Overlay', 'PSD')
src = {}
for d in (build, os.path.join(build, 'clim')):
    for f in os.listdir(d):
        p = os.path.join(d, f)
        if os.path.isfile(p) and f.lower().endswith(('.png', '.psd')):
            src.setdefault(f, p)
copied, missing = [], []
for top in ('IGS', 'IOAA'):
    for sub in SUBS:
        folder = os.path.join(arch, top, sub)
        if not os.path.isdir(folder): continue
        for f in sorted(os.listdir(folder)):
            dst = os.path.join(folder, f)
            if f not in src: missing.append(os.path.relpath(dst, arch)); continue
            if not filecmp.cmp(src[f], dst, shallow=False):
                shutil.copyfile(src[f], dst)
                if not filecmp.cmp(src[f], dst, shallow=False): raise SystemExit(f'copy differs: {dst}')
                copied.append(os.path.relpath(dst, arch))
print(f'copied {len(copied)} files; {len(missing)} archive files not in this build')
for c in copied: print('  updated:', c)
for m in missing: print('  not rebuilt:', m)
with open(os.environ.get('GITHUB_STEP_SUMMARY', os.devnull), 'a') as fh:
    fh.write(f'### Map-Archive\n\n{len(copied)} files updated, {len(missing)} not rebuilt in this run.\n')
