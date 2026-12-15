"""bug04 (evaluate.py:814): boundary route tests the raw `word` argument (`if word:`), so a word of power 0
({(e,i): 0}, README section 1: p in Z>=0, power 0 = no insertion; the bulk route accepts it) raises
UnsupportedCase('current word').
"""
import common  # noqa: F401
from evaluate import evaluate, UnsupportedCase

bd = {"t": [1], "eta": 1, "vertices": [1]}
print("word=None:      ", evaluate([(0, 1)], 0, 1, None, boundary=bd).value)
print("bulk control, word {(0,0): 0} at (1,0):", evaluate([(0, 1)], 1, 0, [[2]], word={(0, 0): 0}).value)
try:
    print("word {(0,0): 0}:", evaluate([(0, 1)], 1, 1, [[2]], word={(0, 0): 0}, boundary=bd).value)
    print("RESULT no failure")
except UnsupportedCase as e:
    print("word {(0,0): 0}: UnsupportedCase", str(e)[:80])
    print("RESULT BUG reproduced")
