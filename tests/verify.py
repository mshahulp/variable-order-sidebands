"""Verify (a) frozen files against the checksums recorded in the prospective specifications and (b) downloaded data files in data/ (those present)."""
import hashlib, os, sys
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def h(p): return hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]
FROZEN = {  # path -> sha256 prefix recorded before the runs (R4 and R5 prospective specifications, Project docs R4_prereg_15dec / R5_prereg_16dec)
 'core/vocaputo.py': '49f706de36570d5a',
 'campaigns/R4/package/campaign.py': 'c3af633c1ecb510b', 'campaigns/R4/package/ctrl_params_R4.json': '64ee2588714bef38',
 'campaigns/R4/freeze_R4.py': '7f76ac49f218d869', 'campaigns/R4/predictions_R4.json': '441dfd940847e54e', 'campaigns/R4/analysis_R4.py': '39f91a19ef91af2c',
 'campaigns/R5/package/campaign.py': '4c18aea130895956', 'campaigns/R5/package/ctrl_params_R5.json': 'f574d5599e135764',
 'campaigns/R5/freeze_R5.py': '08903b0b787f945e', 'campaigns/R5/predictions_R5.json': 'c9b96c8ae736b10e', 'campaigns/R5/analysis_R5.py': 'fdae9fd4e124411b',
 'campaigns/c1/package/vocaputo.py': 'caf9d6d1b5215340', 'campaigns/c1/package/ctrl_params.json': 'd96b8d0bf1f05c36', 'campaigns/c1/package/campaign.py': '12a1afce467ac727',
}
DATA = {'c1_results_main.jsonl': 'fa9061540a84e4a8', 'cR_results_main.jsonl': 'f644bce8ed04d65e', 'cR2_results_main.jsonl': '55c5ed0270b2723d',
        'cR3_results_main.jsonl': 'f9b0bdfc69853349', 'cR4_results_main.jsonl': 'c232f52f3d744a57', 'cR5_results_main.jsonl': '6b652c15db9a1807'}
bad = 0
for p, want in FROZEN.items():
    f = os.path.join(REPO, p)
    got = h(f) if os.path.exists(f) else 'MISSING'
    ok = got == want; bad += not ok; print(('ok   ' if ok else 'FAIL ') + p, got if not ok else '')
d = os.environ.get('VOSB_DATA', os.path.join(REPO, 'data'))
for n, want in DATA.items():
    f = os.path.join(d, n)
    if os.path.exists(f):
        got = h(f); ok = got == want; bad += not ok; print(('ok   ' if ok else 'FAIL ') + 'data/' + n, got if not ok else '')
    else: print('skip ' + 'data/' + n + ' (not present)')
sys.exit(1 if bad else 0)
