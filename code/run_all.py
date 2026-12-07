#!/usr/bin/env python3
"""HYPERQC-003-P referee bundle: deterministic launch + independently checked exit markers.

Use `python code/run_all.py --mode all --output checks/new-run` from the archive root.
No author research paths are needed. Every execution is a new replay and never
relabels earlier logs as historical outputs.
"""
import argparse, json, os, platform, re, subprocess, sys, time
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
TASKS={
  'local_exact':('pure_python_local_certificate.py', 'rational', ['PURE-PYTHON EXACT LOCAL CERTIFICATE: PASS','T2    dim=90']),
  'self_product_exact':('verify_self_product.py','rational', ['SELF-PRODUCT NEGATIVE T2 EXACT CERTIFICATE: PASS','-332721/100000000']),
  'border_schur_exact':('exact_T2prime_inertia_schur.py','rational',['EXACT_T2PRIME_INERTIA_PASS','LOCAL_T2PRIME_NEGATIVE_INERTIA_EXACT 1']),
  'complex_coordinate_exact':('verify_coordinates.py','rational',['COORDINATE_IDENTITIES_EXACT_PASS','exact full entries 8100','exact full entries 21609']),
  'W_coefficient_integer_exact':('verify_W_coeff.py','rational',['COEFFICIENT_W_FOCK_CHECK_PASS','r=5: W implements Nhat*a_i entrywise']),
  'local_t2prime_scan_float':('verify_local_t2prime_minima.py','numeric',['INDEPENDENT STANDARD T2PRIME MINIMA: PASS','0.018915404774','-0.002248150526']),
  'four_sector_scan_float':('reproduce_supp_lambda_scan.py','numeric',['DONE / DEFINED_PATH_NO_RANDOMNESS','+0.00762906','-0.00124514','+0.00534830']),
  'full_product_inertia_float':('full_t2_inertia_raw_witness.py','numeric',['GATE C FAILURE CONTROL','T2 global dimension 792']),
}

def inspect(task,out):
    if task=='complex_coordinate_exact':
        got=[int(v) for v in re.findall(r'exact full entries (\d+)',out)]
        assert got==[8100,21609,8100] and sum(got)==37809,got
    elif task=='full_product_inertia_float':
        lines=[l for l in out.splitlines() if l.startswith('BLOCK ')]
        assert len(lines)==4,lines
        neg=[int(re.search(r'n_neg (\d+)',l).group(1)) for l in lines]
        assert sorted(neg)==[0,0,1,1] and sum(neg)==2,(neg,lines)
        assert sorted(int(re.search(r'dim (\d+)',l).group(1)) for l in lines)==[90,90,306,306]
        # This older code prints a different local +charge border. Its local
        # eigenvalue is not the standard 96x96 particle-form T2' minimum.
    elif task=='four_sector_scan_float':
        lines=[l for l in out.splitlines() if re.match(r'^0\.(90|96)\s+',l)]
        assert len(lines)==3,lines
    elif task=='border_schur_exact':
        assert 'LEADING_MINOR_SIGNS [1, -1, -1, -1, -1, -1, -1]' in out


def env():
    obj={'python':sys.version,'platform':platform.platform(),'executable':sys.executable}
    for name in ('numpy','scipy','sympy'):
        try:
            mod=__import__(name)
            obj[name]=mod.__version__
        except ImportError:
            obj[name]='not installed'
    return obj

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['all','rational','numeric'],default='all')
    p.add_argument('--output',default='checks/new-run')
    p.add_argument('--timeout',type=int,default=180)
    p.add_argument('--isolated-subprocess',action='store_true',help='Opt-in Python -I for child tests; requires dependencies on isolated sys.path')
    args=p.parse_args()
    dest=ROOT/args.output
    dest.mkdir(parents=True,exist_ok=True)
    results=[]
    (dest/'ENVIRONMENT.json').write_text(json.dumps(env(),ensure_ascii=False,indent=2)+'\n')
    print('Referee suite:',args.mode,'/ logs:',dest,flush=True)
    for name,(script,kind,tokens) in TASKS.items():
        if args.mode!='all' and kind!=args.mode:continue
        start=time.monotonic()
        try:
            subprocess_cmd=[sys.executable]+(['-I'] if args.isolated_subprocess else [])+[str(ROOT/'code'/'replay'/script)]
            r=subprocess.run(subprocess_cmd,cwd=ROOT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=args.timeout)
            output=r.stdout
            ok=r.returncode==0 and all(x in output for x in tokens)
            if ok:inspect(name,output)
            status='PASS' if ok else 'FAIL'
        except Exception as e:
            output=str(e)+'\n';status='FAIL';r=None
        (dest/f'{name}.log').write_text(output)
        if status=='FAIL' and ('ModuleNotFoundError' in output or 'ImportError:' in output):
            status='SKIP_DEPENDENCY'
        record={'test':name,'evidence_type':'exact integer Fock coefficients' if name=='W_coefficient_integer_exact' else 'exact rational' if kind=='rational' else 'floating point regression','source':str(Path('code/replay')/script),'result':status,'returncode':getattr(r,'returncode',None),'failure_type':('dependency' if status=='SKIP_DEPENDENCY' else 'test_failure' if status=='FAIL' else None),'elapsed_seconds':round(time.monotonic()-start,3),'log':str((dest/f'{name}.log').relative_to(ROOT))}
        results.append(record)
        print(name,status,f"({record['elapsed_seconds']} s)",flush=True)
    passed=all(x['result']=='PASS' for x in results)
    (dest/'RESULTS.json').write_text(json.dumps({'all_pass':passed,'tests':results},indent=2)+'\n')
    summary={s:sum(x['result']==s for x in results) for s in ('PASS','SKIP_DEPENDENCY','FAIL')}
    print(f"RUN COMPLETED: {summary['PASS']} PASS / {summary['SKIP_DEPENDENCY']} SKIP_DEPENDENCY / {summary['FAIL']} FAIL; total={len(results)}. Universal theorem still requires reading the analytic proof.",flush=True)
    return 0 if passed else 1
if __name__=='__main__':raise SystemExit(main())
