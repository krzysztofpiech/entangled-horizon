"""Look up only published DOI strings via Crossref's public endpoint."""
from pathlib import Path
import concurrent.futures as cf, re, urllib.request, json
s=next(Path('pkg').glob('*.tex')).read_text()
doi=re.findall(r'\\href\{https://doi.org/([^}]+)\}',s)
def lookup(d):
    try:
        r=urllib.request.urlopen('https://api.crossref.org/works/'+d,timeout=18)
        j=json.load(r)['message']
        return [d,j.get('title'),[k.get('family') for k in j.get('author',[])],j.get('container-title'),j.get('volume'),j.get('page'),j.get('article-number'),j.get('published')]
    except Exception as e: return [d,str(e)]
with cf.ThreadPoolExecutor(3) as pool:
    for row in pool.map(lookup,doi): print(*row,flush=True)
