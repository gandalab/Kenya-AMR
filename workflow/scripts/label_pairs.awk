# Reads bwa mem output; passes on the primary records of every pair with its best cattle score in the read name
# (_AS<score>, or _ASnone when neither mate matches). Pairs with a match also go to the discard command.
# -v discard=COMMAND   -v scores=FILE (pairs in, pairs with a match, and those pairs per score bin of 10)
BEGIN { FS = OFS = "\t" }
/^@/ { print; print | discard; next }
$2 >= 256 { next }
{
    if ($1 != id) { finish(); id = $1; best = 0; hit = 0; k = 0 }
    rec[++k] = $0
    if (int($2 / 4) % 2 == 0) {
        hit = 1
        for (i = 12; i <= NF; i++) if ($i ~ /^AS:i:/) { s = substr($i, 6) + 0; if (s > best) best = s }
    }
}
function finish(   j, r) {
    if (id == "") return
    if (k != 2) { print "ERROR: " k " primary records for " id > "/dev/stderr"; bad = 1; exit 1 }
    pairs++
    if (hit) { matched++; bin[int(best / 10) * 10]++ }
    for (j = 1; j <= 2; j++) {
        r = id "_AS" (hit ? best : "none") substr(rec[j], length(id) + 1)
        print r
        if (hit) print r | discard
    }
}
END {
    if (bad) exit 1
    finish()
    if (bad) exit 1
    if (close(discard) != 0) exit 1
    print "pairs_in", pairs + 0 > scores
    print "pairs_with_match", matched + 0 > scores
    for (b = 0; b <= 300; b += 10) if (b in bin) print b, bin[b] > scores
}
