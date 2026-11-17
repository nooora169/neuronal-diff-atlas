# stand-in for LDSC's ldsc.py: records the call and writes the expected output file
import sys
a = sys.argv
out = a[a.index("--out") + 1]
open(out + (".l2.ldscore.gz" if "--l2" in a else ".cell_type_results.txt"), "w").write("stub\n")
print("ldsc.py", *a[1:])
