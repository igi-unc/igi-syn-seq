"""Read `check_sex_chromosome_depth`'s source without importing acceptance.py, which pulls in pysam
and the site paths. The test asserts on structure, so the text is what it needs."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))


def check_src():
    src = open(os.path.join(os.path.dirname(HERE), "acceptance.py")).read()
    i = src.index("def check_sex_chromosome_depth")
    j = src.index("\ndef ", i + 1)
    return src[i:j]
