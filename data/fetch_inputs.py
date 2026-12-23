"""Download original public NHANES files or check an existing directory against frozen hashes."""
import argparse, csv, hashlib, shutil, urllib.request
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlparse, unquote

class Links(HTMLParser):
    def __init__(self):
        super().__init__();self.hrefs=[]
    def handle_starttag(self,tag,attrs):
        if tag=='a' and dict(attrs).get('href'): self.hrefs.append(dict(attrs)['href'])

def hashfile(path):
    with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('out',type=Path);parser.add_argument('--download',action='store_true')
    args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    links={}
    with Path(__file__).with_name('public_inputs.csv').open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            name=row['file'];p=args.out/name
            if not p.exists() and args.download:
                page=row['cycle_index']
                if page not in links:
                    with urllib.request.urlopen(page,timeout=60) as resp: html=resp.read().decode('utf-8',errors='replace')
                    parser=Links();parser.feed(html)
                    links[page]={Path(unquote(urlparse(ref).path)).name.upper():urljoin(page,ref) for ref in parser.hrefs}
                url=links[page].get(name.upper())
                if not url: raise RuntimeError(f'{name}: see {page} for release or updated data link')
                tmp=p.with_suffix('.XPT.partial')
                print('Downloading',name,url,flush=True)
                with urllib.request.urlopen(url,timeout=180) as resp,tmp.open('wb') as w: shutil.copyfileobj(resp,w,1024**2)
                if hashfile(tmp)!=row['sha256']: raise ValueError(f'Download hash differs for {name}; review release history.')
                tmp.rename(p)
            if not p.exists() or hashfile(p)!=row['sha256']: raise ValueError(f'Missing or different bytes: {name}')
            print(name,'OK',flush=True)
if __name__=='__main__': main()
