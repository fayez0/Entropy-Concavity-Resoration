from pathlib import Path
import json, math, sys

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs'
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'src'))

from entropy_concavity import generalized_gaussian_endpoint, h4_curvature, local_gaussian_threshold, outer_thresholds, conditional_outer_thresholds, h4_certificate_bound

Aplus, Aminus = outer_thresholds()
Cplus, Cminus = conditional_outer_thresholds()
eta = local_gaussian_threshold()

data = {
    'A_plus': Aplus,
    'A_minus': Aminus,
    'conditional_A_plus': Cplus,
    'conditional_A_minus': Cminus,
    'eta_star': eta,
    'generalized_gaussian': {str(p): generalized_gaussian_endpoint(p) for p in [1.6,1.8,2.0,2.2,3.0,4.0]},
    'h4_spot_checks': {},
    'h4_certificate_at_q_5_over_8': h4_certificate_bound(1/256),
}
for q in [0.5, 4/7, 5/8]:
    data['h4_spot_checks'][f'q={q:.12g}'] = {str(t): h4_curvature(0.01,q,t,nodes=260) for t in [0.0,0.1,0.25,0.5]}

assert abs(Aplus - 0.05429767523217882) < 1e-14
assert abs(Aminus - 0.005493984878834708) < 1e-14
assert abs(Cplus - 1/26) < 1e-16
assert abs(Cminus - 1/208) < 1e-16
assert 0.188469 < eta < 0.188470
assert data['h4_certificate_at_q_5_over_8'] < -0.1

path = OUT / 'validation.json'
path.write_text(json.dumps(data, indent=2))
print(path)
print(json.dumps(data, indent=2)[:4000])
