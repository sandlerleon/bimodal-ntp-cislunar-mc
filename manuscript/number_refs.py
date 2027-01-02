"""Replace {F:key}/{T:key} placeholders in bimodal_jsr_src.md by figure/table numbers in order of first
citation (AIAA style: 'Fig. N' in text and captions, 'Figure N' at the start of a sentence, 'Table N')."""
import re, sys
src, out = sys.argv[1], sys.argv[2]
s = open(src, encoding="utf-8").read()
num = {"F": {}, "T": {}}
for m in re.finditer(r"\{([FT]):([a-z]+)\}", s):
    k, key = m.group(1), m.group(2)
    num[k].setdefault(key, len(num[k]) + 1)
def rep(m):
    k, key = m.group(2), m.group(3); n = num[k][key]; pre = m.group(1)
    if k == "T": return f"{pre}Table {n}"
    start = pre in ("\n", "") or pre.endswith(". ") or pre.endswith("\n")
    return f"{pre}{'Figure' if start and not pre.endswith('**') else 'Fig.'} {n}"
s = re.sub(r"(^|\n|\. |\*\*|[^\n])\{([FT]):([a-z]+)\}", lambda m: rep(m), s)
assert "{F:" not in s and "{T:" not in s
open(out, "w", encoding="utf-8").write(s)
print({k: v for k, v in num.items()})
