# =====================================================================
#  #Circles chemical-space coverage metric  (Xie et al., ICLR 2023)
#  ECFP4 fingerprints + Tanimoto distance, implemented in R.
#
#  #Circles(S; d, t) = max_{C ⊆ S} |C|  s.t.  d(x,y) > t  for all x≠y in C
#
#  i.e. the largest subset of S in which every pair of molecules is more
#  than a Tanimoto distance t apart. This equals the *packing number* of
#  S at radius t. Computing it exactly is NP-hard (a maximum independent
#  set), so the paper's Appendix H gives two greedy approximations that
#  return a valid t-separated set (hence a LOWER BOUND on the true value):
#
#    - Algorithm 3  circles_sequential()   greedy sphere-exclusion
#
#  Threshold convention follows the paper: t is a Tanimoto *distance*
#  in [0,1); t = 0.75 is the recommended default. A pair is "distinct"
#  (allowed to be two separate circle centres) when distance > t, i.e.
#  Tanimoto similarity < 1 - t.
# =====================================================================


# ---------------------------------------------------------------------
# Tanimoto distance between two on-bit sets
#
#    similarity = |A ∩ B| / |A ∪ B|,   distance = 1 - similarity.
# ---------------------------------------------------------------------

tanimoto_sim <- function(a, b) {
    sum(a & b) / sum(a | b)
}

# Is x farther than t (in distance) from EVERY current centre?
# Equivalent to min_{y in centres} d(x,y) > t, with min over ∅ = +Inf.
.is_new_circle <- function(x, centre_bitsets, t) {
  for (y in centre_bitsets) {
    # early exit: similarity >= 1 - t  <=>  distance <= t  -> too close
    if (tanimoto_sim(x, y) >= 1 - t) return(FALSE)
  }
  TRUE
}

# ---------------------------------------------------------------------
#  Algorithm — sequential greedy sphere-exclusion
#
#    Shuffle S, walk through it once, keep a molecule as a new circle
#    centre iff it lies more than t away from all centres kept so far.
#    Returns the centre count and the centre indices (into `bitsets`).
#    The returned set is guaranteed t-separated, so count <= true #Circles.
# ---------------------------------------------------------------------


circles_sequential <- function(bitsets, t = 0.75, shuffle = TRUE, seed = NULL) {
    n <- length(bitsets)
    if (n == 0L) return(list(count = 0L, centers = integer(0)))
    if (!is.null(seed)) set.seed(seed)
    ord <- if (shuffle) sample.int(n) else seq_len(n)
    
    centers      <- integer(0)   # indices into bitsets
    pb <- progress::progress_bar$new(total = n)
    for (i in ord) {
        pb$tick()
        x <- bitsets[[i]]
        if (.is_new_circle(x, bitsets[centers], t)) {
            centers      <- c(centers, i)
        }
    }
    return(length(centers))
}

