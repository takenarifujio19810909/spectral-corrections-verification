"""Check extracted bytes and rerun finite algebraic controls in a fresh process."""
from pathlib import Path
import hashlib, json, subprocess, sys
ROOT=Path(__file__).resolve().parent

def require(value, msg):
    if not value:
        raise RuntimeError(msg)

REQUIRED = {
    '.gitattributes',
    'CITATION.cff',
    'LICENSE.txt',
    'README.md',
    'README_JA.md',
    'Tolerance.csv',
    'check.py',
    'check_results.json',
    'expected.json',
    'figure.py',
    'geometry.py',
    'independent_checks.py',
    'output_expected.json',
    'output_tolerance.py',
    'requirements-check.txt',
    'requirements.txt',
    'review.py',
    'spectral_tests/README_spectral_mass.md',
    'spectral_tests/expected.json',
    'spectral_tests/spectral_mass_check.py',
    'tolerance_figure.py',
}


def verify_manifest(root):
    """Pin the full inventory, including expected outputs. A checksum is not a signature."""
    file = root / 'SHA256SUMS.txt'
    if file.is_symlink():
        raise ValueError('Unexpected manifest link')
    seen = set()
    for row in file.read_text(encoding='utf-8').splitlines():
        digest, name = row.split('  ', 1)
        if name not in REQUIRED or name in seen:
            raise ValueError('Unexpected or duplicate entry: ' + name)
        path = root / name
        if path.resolve() != path or not path.is_file():
            raise ValueError('Missing or linked file: ' + name)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('File mismatch: ' + name)
        seen.add(name)
    missing = REQUIRED - seen
    if missing:
        raise ValueError('Missing manifest entries: ' + str(sorted(missing)))
    print('SHA-256 entries checked:', len(seen), flush=True)


def unique_object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError('Duplicate key in a JSON object')
    return obj


def strict_json(data):
    def invalid(token):
        raise ValueError('Invalid number: ' + token)
    return json.loads(data, object_pairs_hook=unique_object, parse_constant=invalid)


def canonical(value):
    # Unlike equality between Python objects, this distinguishes 0 from false.
    return json.dumps(value, sort_keys=True, allow_nan=False, ensure_ascii=True)


def exact_crosscheck(lines):
    """Rebuild the two printed constants without a symbolic algebra package."""
    from fractions import Fraction as Q
    # Half-angle components are 3/sqrt(10) and 1/sqrt(10).
    a = Q(1, 2)
    distance2 = max(Q(0), 3*a - 1)**2 / 10
    # From tan(theta*/2) = a, recover the cosine and sine of theta*.
    cos_star = (1-a*a)/(1+a*a)
    sin_star = 2*a/(1+a*a)
    rotation = Q(4,5)*cos_star + Q(3,5)*sin_star
    require(distance2 == Q(lines['squared_minimum']) == Q(1,40), 'squared minimum')
    require(rotation == Q(lines['critical_extra_rotation_cosine']) == Q(24,25), 'cosine')
    print('Rational cross-check: squared minimum', distance2, 'and cosine', rotation)


def test(script,expected,*args):
    proc=subprocess.run([sys.executable,'-I','-B',script,*args],cwd=ROOT,capture_output=True)
    if proc.returncode:
        sys.stderr.buffer.write(proc.stderr)
        raise RuntimeError(script)
    actual=strict_json(proc.stdout)
    wanted=strict_json((ROOT/expected).read_text(encoding='utf8'))
    require(canonical(actual)==canonical(wanted),script+' result differs')
    print('MATCH',script,flush=True)
    return actual

if __name__=='__main__':
    verify_manifest(ROOT)
    test('check.py','expected.json')
    test('independent_checks.py','check_results.json')
    test('spectral_tests/spectral_mass_check.py','spectral_tests/expected.json','--check')
    output = test('output_tolerance.py','output_expected.json')
    exact_crosscheck(output['lines'])
    print('PASS. Four sets of finite controls. General statements require mathematical review.')
