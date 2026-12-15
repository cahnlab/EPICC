# How many cmscan build_structural_rna_db runs at once when its threads must
# add up to the job's own (a job not confined to its cores).
#
# Input: the chunk sizes in bytes, one per line, largest first (the order the
# chunks are scanned in). Variables: T, the job's threads; max, the most
# cmscan at once (memory); mem, the memory shared out in MB, and big, the
# largest chunk in Mb, which set the most threads one cmscan may take when n
# run at once, as the rule's shell does: (mem / n - 700 - 2 * big) / 125,
# from 1 to T. Output: the count of cmscan at once, from 1 to max, with the
# shortest modelled wall time when T threads are shared evenly over them,
# the largest chunks taking the remainder, each within that cap.
#
# The model: a chunk's work is its size; cmscan --cpu c runs 1x, 2.8x and
# 6.8x faster than one thread at c = 1, 4 and 16 (Rfam 15.1, --cut_ga,
# measured on 200 kb), linear in between and, unmeasured, slowly rising past
# 16 (9x at 64). Only the shape matters, not the rate: the count with the
# shortest time is the same whatever the seconds per Mb.
#
# Running one cmscan per thread gives every chunk one thread, the largest
# chromosome's included, so the scan waits on it at 1x; running fewer gives
# the large chunks more threads but idles cores once the queue is empty.
# Which wins depends on the sizes, so each count is tried. The cost grows
# with the threads squared times the chunks: 0.01 s or less for the usual
# genomes, about 17 s for 20,000 chunks of 1 Mb or more and 64 threads.
function speed(c) {
    if (c <= 1) return c
    if (c <= 4) return 1 + (c - 1) * 1.8 / 3
    if (c <= 16) return 2.8 + (c - 4) * 4 / 12
    return 6.8 + (c - 16) * 2.2 / 48
}
function cap_of(n,    c) {
    c = int((int(mem / n) - 700 - 2 * big) / 125)
    if (c > T) c = T
    return c < 1 ? 1 : c
}
function threads_of(q, n, cap,    share, c) {
    share = int(T / n)
    c = (q <= T % n) ? share + 1 : share
    if (c > cap) c = cap
    return c < 1 ? 1 : c
}
NF { s[++k] = $1 + 0 }
END {
    if (k == 0) { print 1; exit }
    top = (max < k) ? max : k
    if (top < 1) top = 1
    best = -1
    for (n = 1; n <= top; n++) {
        cap = cap_of(n)
        t = 0; nr = 0; q = 1
        while (q <= k || nr > 0) {
            while (q <= k && nr < n) {
                nr++; w[nr] = s[q]; c[nr] = threads_of(q, n, cap); q++
            }
            dt = -1
            for (i = 1; i <= nr; i++) {
                r[i] = speed(c[i]); x = w[i] / r[i]
                if (dt < 0 || x < dt) dt = x
            }
            t += dt; m = 0
            for (i = 1; i <= nr; i++) {
                w[i] -= r[i] * dt
                if (w[i] > 1e-9 * s[1]) { m++; w[m] = w[i]; c[m] = c[i] }
            }
            nr = m
        }
        # Strictly shorter only, so a tie keeps the smaller count.
        if (best < 0 || t < best * (1 - 1e-9)) { best = t; bn = n }
    }
    print bn
}
