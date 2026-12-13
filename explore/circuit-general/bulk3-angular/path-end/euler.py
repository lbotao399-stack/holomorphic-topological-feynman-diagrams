"""Calibrated real Euler integration of the index-163 plane."""
from argparse import ArgumentParser
from contextlib import redirect_stdout
import json
from pathlib import Path
import sys

from endpoint import digest, check
from ladder_regulator_check import calibrate, equations, strings
from regulator import add_multiple


def evaluate(rows, bank, originals):
    moments = equations(rows)
    check(max(moments)==0,'Expected poles and a finite coefficient')
    witnesses = {}
    finite = None
    for power,row in sorted(moments.items()):
        rest,proof = bank.clear(row)
        check(not rest,(power,rest))
        represented = {}
        for key,coefficient in proof.items():
            add_multiple(represented,originals[key],coefficient)
        check(represented==row,'Exact moment identity')
        value = strings(bank.evaluate(proof))
        if power<0:
            check(not value,(power,value))
        else:
            finite = value
        witnesses[str(power)] = strings(proof)
    return dict(plane_rows=len(rows),plane_sha256=digest(sorted(rows)),
                channels=finite,witnesses=witnesses)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('planes',type=Path,nargs='+')
    args = parser.parse_args()
    with redirect_stdout(sys.stderr):
        bank,originals,_ = calibrate()
    results = [evaluate(json.loads(path.read_text()),bank,originals) for path in args.planes]
    check(all(r['channels']==results[0]['channels'] for r in results),'Different finite parts')
    print(json.dumps(results,sort_keys=True,indent=1))


if __name__=='__main__':
    main()
