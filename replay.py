"""Serial offline replay using an installed Lean 4.19.0 and prebuilt Mathlib."""
import os
from pathlib import Path
import re
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
env = dict(os.environ, LEAN_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
if env.get('MATHLIB_ROOT'):
    root = Path(env['MATHLIB_ROOT']).resolve()
    dirs = [root/'.lake/build/lib/lean', *sorted(root.glob('.lake/packages/*/.lake/build/lib/lean'))]
    env['LEAN_PATH'] = os.pathsep.join(str(d) for d in dirs)
lean = os.environ.get("LEAN","lean")
start = time.monotonic()
peaks = []


def footprint(pid):
    # Darwin sys/resource.h, rusage_info_v4. Two words for ri_uuid,
    # then 28 counters before ri_lifetime_max_phys_footprint.
    if sys.platform != 'darwin':
        return None
    try:
        import ctypes
        usage = (ctypes.c_uint64*64)()
        read = ctypes.CDLL(None).proc_pid_rusage
        if read(pid,4,ctypes.byref(usage)) == 0 and usage[30]:
            return usage[30]
    except (ImportError, AttributeError, OSError):
        pass
    return None


def run(*args):
    t0 = time.monotonic()
    with subprocess.Popen(args, cwd=here, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True) as result:
        output = result.stdout.read()
        peaks.append(footprint(result.pid))  # before reaping this child
    print(output,end='',flush=True)
    if result.returncode:
        raise SystemExit(result.returncode)
    print(f'{args[-1]}  {time.monotonic()-t0:.2f} seconds',flush=True)
    return output


def audit(file,theorems):
    text = run(lean,'-j1','-DwarningAsError=true',file+'.lean')
    allowed = {'propext','Quot.sound','Classical.choice'}
    for theorem in theorems.split():
        name = "'Shuffle."+theorem+"'"
        if name+" does not depend on any axioms" in text:
            continue
        hit = re.search(re.escape(name)+r' depends on axioms:\s*\[([^\]]*)\]',text)
        if not hit or not {x.strip() for x in hit[1].split(',')} <= allowed:
            raise SystemExit('Axiom audit failed for '+name)


if __name__ == '__main__':
    if not re.search(r'version 4\.19\.0[, )]',run(lean,'--version')):
        raise SystemExit('Need Lean 4.19.0')
    audit('Overlap','tripleSum quadrupleSum gram')
    audit('Bound','rankCap overlapCap diagonalLoss shuffleError')
    audit('Sharp','orthogonal tightFour')
    audit('Gain','expand gain')
    run(sys.executable,'-B','check.py')
    run(sys.executable,'-B','demo.py')
    print(f'PASS in {time.monotonic()-start:.2f} seconds')
    if sys.platform in ('darwin','linux'):
        import resource
        scale = 1024**2 if sys.platform == 'darwin' else 1024
        print('Peak child RSS, MiB',round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/scale,1))
    parent = footprint(os.getpid())
    if parent and all(peaks):
        print('Lifetime peak physical footprints in bytes, child order',peaks,'driver',parent)
        print('Max child plus driver peaks, MiB',round((max(peaks)+parent)/1024**2,1))
