"""Check that this interpreter can run MCMC engine v2. Exit code 0 = ready.
Kept compatible with old Pythons so it can diagnose them."""
import importlib
import sys

ok = True
if sys.version_info < (3, 8):
    print('    TOO OLD  Python %d.%d (engine v2 needs >= 3.8)' % sys.version_info[:2])
    ok = False
for m in ('numpy', 'pandas', 'emcee', 'h5py', 'CosmoBolognaLib'):
    try:
        mod = importlib.import_module(m)
        print('    ok       %-16s %s' % (m, getattr(mod, '__version__', '')))
    except Exception as e:
        ok = False
        print('    MISSING  %-16s %s' % (m, str(e)[:90]))
sys.exit(0 if ok else 1)
