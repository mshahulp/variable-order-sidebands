"""Freeze calibrations and record checksums before the held-out campaign."""
import json, hashlib, datetime
import numpy as np
import ctrl_pipeline as cp

dev = [0.8, 1.0, 1.2]
dense = list(np.linspace(0.7, 1.6, 60))
params = {
    'C': cp.calibrate('C', [1.0]),
    'CD': cp.calibrate('CD', dev),
    'CDdense': cp.calibrate('CD', dense),
}
files = ['vocaputo.py', 'ctrl_pipeline.py', 'hill.py', 'campaign.py']
sha = {f: hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in files}
out = {
    'frozen_at_utc': datetime.datetime.utcnow().isoformat() + 'Z',
    'model': {'alpha0': cp.a0, 'delta': cp.d, 'Omega': cp.Om},
    'params': {k: [float(x) for x in v] for k, v in params.items()},
    'calibration_sets': {'C': [1.0], 'CD': dev, 'CDdense': 'linspace(0.7,1.6,60), oracle only'},
    'sha256': sha,
}
json.dump(out, open('FREEZE.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
