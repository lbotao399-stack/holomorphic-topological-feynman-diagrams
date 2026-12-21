"""Replay the packed, exact physical cubic source certificate."""
import json
from pathlib import Path
import sys
from hepp_w5_source_cubic_18mode_assembler import assemble
from hepp_w5_source_cubic_sign_check import packet

p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("hepp_w5_source_cubic_physical_receipt.json")
x=json.loads(p.read_text())
args=("projectors","derivatives","modes","w4","support","endpoint","second")
actual=assemble(*(x[key] for key in args))
assert actual==x["expected"]
assert packet(actual)==x["signs"]
print(json.dumps({"coefficient":actual,"signs":x["signs"]},indent=2))
