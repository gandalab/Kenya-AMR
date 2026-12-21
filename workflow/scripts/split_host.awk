# Reads bwa mem output (both mates of a pair together) and passes on only the pairs that are not cattle.
# A pair is cattle when the best alignment score of either mate is at least min_score.
# Primary records are passed on unchanged, so samtools fastq restores the original reads.
# -v min_score=N  -v stats=FILE (pairs in, pairs removed, and pairs per best score in bins of 10)
BEGIN { FS = OFS = "\t" }
/^@/ { print; next }
$2 >= 256 { next }                       # secondary and supplementary alignments
{
    if ($1 != id) { finish(); id = $1; best = 0; k = 0 }
    rec[++k] = $0
    if (int($2 / 4) % 2 == 0)
        for (i = 12; i <= NF; i++)
            if ($i ~ /^AS:i:/) { s = substr($i, 6) + 0; if (s > best) best = s }
}
function finish(   j) {
    if (id == "") return
    if (k != 2) { print "ERROR: " k " primary records for " id > "/dev/stderr"; bad = 1; exit 1 }
    pairs++
    bin[int(best / 10) * 10]++
    if (best >= min_score) removed++
    else for (j = 1; j <= 2; j++) print rec[j]
}
END {
    if (bad) exit 1
    finish()
    if (bad) exit 1
    print "pairs_in", pairs + 0 > stats
    print "pairs_removed_as_host", removed + 0 > stats
    print "min_alignment_score", min_score > stats
    for (b = 0; b <= 300; b += 10) if (b in bin) print "best_score_" b "_to_" b + 9, bin[b] > stats
}
