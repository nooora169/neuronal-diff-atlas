# stand-in for LDSC's make_annot.py: records the call and writes an empty annotation
import sys
a = sys.argv
open(a[a.index("--annot-file") + 1], "w").close()
print("make_annot.py", *a[1:])
