from pathlib import Path
from hashlib import sha256
import re

prefix = Path("PREFIX.log").read_bytes()
assert sha256(prefix).hexdigest() == "513f0737100c15ea9a3c0fe7a4abd20b6546063cad2c148eedf30b3247f1bd68"
base = Path("band.cpp").read_bytes()
assert sha256(base).hexdigest() == "1b546f5e26b0027eba2e36b1e4e9c5bb1ee8a3e06557bc43e6cc3fdb249ff63c"
res = Path("resume.cpp").read_bytes()
assert sha256(res).hexdigest() == "43259939ee474119fd50b273c2fd88ac6db574a0011f7c96f22a1a8f5c89eecd"
s = base.decode()
a = " for(int nn=0;nn<32;nn++){"
assert s.count(a) == 1
lines = prefix.decode().splitlines()
D = str(2**96)
assert len(lines) == 33
assert lines[0] == f"uniform alias [10670476209596695043,10670476209596695045] / {D}"
assert lines[1] == f"true phase [11921434861444788636713,11921434861444788636714] / {D}"
seed = " // These interval numerators come from a hash-pinned complete prefix.\n"
seed += ' need(error.l==Z("10670476209596695043")&&error.h==Z("10670476209596695045"),"prefix alias");\n'
seed += ' need(phase.l==Z("11921434861444788636713")&&phase.h==Z("11921434861444788636714"),"prefix phase");\n'
for i, line in enumerate(lines[2:]):
    m = re.fullmatch(r"node ([0-9]+) aliased prephase \[(-?[0-9]+),(-?[0-9]+)\] / ([0-9]+)", line)
    assert m and int(m[1]) == i and int(m[2]) <= int(m[3]) and m[4] == D
    seed += f' fval[{i}]=I{{Z("{m[2]}"),Z("{m[3]}")}};\n'
seed += ' std::cout<<"reused verified node enclosures 0 through 30\\n";\n for(int nn=31;nn<32;nn++){'
assert s.replace(a, seed).encode() == res
print("PASS exact complete prefix and byte-equivalent node-31 continuation")
