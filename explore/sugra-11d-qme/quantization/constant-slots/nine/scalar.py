"""Two-wave test of the nine-constant scalar determinant coefficient."""
import sys
from pathlib import Path
source = Path(__file__).resolve().parents[1]/'ten'/'two_waves.py'
code = source.read_text()
for old, new in (
        ('D = 11','D = 10'),
        ('3 * D + 1 - s', '3 * D + 2 - s'),
        ('lens = (1, p, q)', 'lens = (0, p, q)'),
        ('joint(4, 5, range(12, 16))','joint(4, 5, range(11, 15))'),
        ('X = columns(h, s)\n    M = []','X = [pair for pair in columns(h, s) if pair[0] <= 12]\n    M = []'),
        ('first(4, 7, range(11, 16), 11)','first(4, 7, range(10, 12), 11)')):
    assert old in code
    code = code.replace(old,new)
sys.argv.append('--marked')
exec(compile(code,str(source),'exec'))
