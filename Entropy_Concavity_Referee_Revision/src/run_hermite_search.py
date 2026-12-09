from pathlib import Path
import argparse, json, sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from entropy_concavity import random_hermite_search

ap=argparse.ArgumentParser(description='Exploratory finite Hermite search; not a proof.')
ap.add_argument('--directions',type=int,default=50)
ap.add_argument('--nodes',type=int,default=120)
ap.add_argument('--q',type=float,default=.5)
ap.add_argument('--max-order',type=int,default=10)
args=ap.parse_args()
res=random_hermite_search(directions=args.directions,nodes=args.nodes,q=args.q,max_order=args.max_order)
print(res)
out=ROOT/'outputs'; out.mkdir(exist_ok=True)
(out/'exploratory_search.json').write_text(json.dumps({'max_curvature':res.max_curvature,'coeffs':res.coeffs,'t':res.t,'note':'exploratory only'},indent=2))
