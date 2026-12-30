"""人工のゲノム・GTF・demux 済み FASTQ と、期待する UMI 数・読みの内訳を作る。

ゲノム: chrA 60 kb、chrB 20 kb。chrB の 5000-5999 は chrA の 40000-40999 と同じ配列 (多重に当たる)。
遺伝子: G1 (+, 2 エキソン)・G2 (-, 2 エキソン)・G3 と G4 (+, 重なる 1 エキソン)。
"""
import gzip, os, random, sys

out = sys.argv[1]
random.seed(1)
os.makedirs(out + "/demux", exist_ok=True)
seq = lambda n: "".join(random.choice("ACGT") for _ in range(n))
rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
A, B = seq(60000), seq(20000)
B = B[:5000] + A[40000:41000] + B[6000:]
with open(out + "/toy.fa", "w") as f:
    for n, s in (("chrA", A), ("chrB", B)):
        f.write(">%s\n" % n + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")

genes = {"G1": ("+", [(1000, 1500), (3000, 3500)]), "G2": ("-", [(10000, 10500), (12000, 12500)]),
         "G3": ("+", [(20000, 21000)]), "G4": ("+", [(20500, 21500)])}   # 0 始まり、終わりは含まない
with open(out + "/toy.gtf", "w") as f:
    for g, (st, ex) in genes.items():
        a = 'gene_id "%s"; gene_biotype "protein_coding";' % g
        f.write("\t".join(["chrA", "toy", "gene", str(ex[0][0] + 1), str(ex[-1][1]), ".", st, ".", a]) + "\n")
        for s, e in ex:
            f.write("\t".join(["chrA", "toy", "exon", str(s + 1), str(e), ".", st, ".", a + ' transcript_id "%s.t";' % g]) + "\n")

L, BC = 81, "AGGATC"
ADAPTER = "GATCGTCGGACT"
umi_pool = ["".join(x) for x in __import__("itertools").product("ACGT", repeat=6)]
random.shuffle(umi_pool)
it = iter(umi_pool)
new_umi = lambda: next(it)
reads = []
def add(s, umi): reads.append((s[:L].ljust(L, "A") if len(s) < L else s[:L], umi))
at = lambda pos, n=L: A[pos:pos + n]
exp = {"exon": {}, "genebody": {}}
def count(gene, n, modes=("exon", "genebody")):
    for m in modes: exp[m][gene] = exp[m].get(gene, 0) + n

for i in range(30):   # G1 のエキソン。1 UMI あたり 2 読み (位置は違う)
    u = new_umi(); add(at(1000 + i * 3), u); add(at(1200 + i * 3), u)
count("G1", 30)
for i in range(10):   # G1 のエキソン 1 - 2 をまたぐ (スプライス)
    k = 25 + i * 3; add(A[1500 - k:1500] + A[3000:3000 + L - k], new_umi())
count("G1", 10)
for i in range(12):   # G2 (-) のエキソン
    add(rc(at(10100 + i * 5)), new_umi())
count("G2", 12)
for i in range(8):    # 短い cDNA + poly(A) + barcode の逆相補 + UMI + アダプタ (どの長さでも 1 分子)
    c = at(3100 + i * 7, 30 + i); add(c + "A" * 22 + rc(BC) + rc(seq(6)) + ADAPTER, new_umi())
count("G1", 8)
for i in range(15):   # G1 のイントロン (exon では No feature)
    add(at(2000 + i * 5), new_umi())
count("G1", 15, ("genebody",))
for i in range(9):    # G1 の逆鎖 (No feature)
    add(rc(at(1100 + i * 5)), new_umi())
for i in range(6):    # G3 と G4 の重なり (Ambiguous)
    add(at(20600 + i * 5), new_umi())
for i in range(7):    # 2 か所に当たる (Multi-mapping)
    add(at(40100 + i * 5), new_umi())
for i in range(5):    # RT プライマー由来 (整列の前に落とす)
    add(seq(6) + BC + "T" * 60, new_umi())
for i in range(4):    # ゲノムに無い配列 (Unmapped)
    add(seq(L), new_umi())

with gzip.open(out + "/demux/s1.fastq.gz", "wt") as f:
    for i, (s, u) in enumerate(reads):
        f.write("@r%d_%s_%s\n%s\n+\n%s\n" % (i, BC, u, s, "I" * L))
open(out + "/demux/total_reads", "w").write("s1\t%d\n" % len(reads))
open(out + "/sheet.tsv", "w").write("fastq_prefix\tgenome\tbarcode\tsample\tgroup\nlib1\ttoy\t%s\ts1\tg\n" % BC)
for m, e in exp.items():
    open(out + "/expected.%s.tsv" % m, "w").write("".join("%s\t%d\n" % (g, e[g]) for g in sorted(e)))
# total trimmed unmapped multimapping nofeatures ambiguity assigned
open(out + "/expected.fate.exon.tsv", "w").write("\t".join(map(str, [len(reads), 5, 4, 7, 24, 6, 90])) + "\n")
