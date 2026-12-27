"""Population of a nation by its name in nations_oil.json (the raster of nations), whatever the spelling of
population_2026.json (review O4: the file writes Nova-Occidentalis, Kiziauke, Lenelia for Mejilia ...)."""
import json, re, unicodedata
_P = json.load(open('population_2026.json'))['population']
ALIAS = {'Mejilia': 'Lenelia', 'Niederöstereich': 'Niederoestereich'}                                   # the nation's key in the file (eurth-map shows it as Mejilia)
def _k(s): return re.sub(r'[^a-z0-9]', '', unicodedata.normalize('NFKD', s).encode('ascii', 'ignore').decode().lower())
_PK = {_k(a): v for a, v in _P.items()}
def key(name):
    """one key for a nation, whichever file spells it (review F160)"""
    return _k(ALIAS.get(name, name))
def pop(name):
    """people in the nation, or None"""
    if name in _P: return _P[name]
    return _PK.get(_k(ALIAS.get(name, name)))
