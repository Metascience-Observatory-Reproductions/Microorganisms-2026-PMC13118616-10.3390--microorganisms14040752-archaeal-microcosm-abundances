# Regenerate Table 2 of PMC13118616 in base R, without Python.
#
# The paper says "All statistical analyses were performed in the R environment". The values are
# NumPy's legacy seed-42 stream (np.random.seed(42)), not one of R's own set.seed() streams, so
# this script rebuilds NumPy's stream by hand:
#   1. np.random.seed(42) initialises the Mersenne Twister with init_genrand(42); R's set.seed()
#      scrambles the seed first. The script computes init_genrand(42) and loads it into .Random.seed.
#   2. R's runif() then returns the same 32-bit outputs as NumPy, scaled by 2^-32. NumPy's
#      random_sample() combines two outputs into one 53-bit double; so does u53() below.
#   3. NumPy's legacy normal() is the polar Box-Muller method with one cached value; gauss()
#      implements it.
#
# Run:  Rscript replay.R     (base R only; exits non-zero if any cell fails to reproduce)

d <- read.csv("archaeal_microcosm_table2.csv", encoding = "UTF-8", colClasses = "character",
              check.names = FALSE)

# --- NumPy's MT19937 state for seed 42, loaded into R -----------------------------------------
mul32 <- function(a, x) {          # (a * x) mod 2^32 in exact double arithmetic
  ah <- a %/% 65536; al <- a %% 65536
  ((al * x) %% 2^32 + ((ah * x) %% 65536) * 65536) %% 2^32
}
init_genrand <- function(s) {
  mt <- numeric(624); mt[1] <- s
  for (i in 2:624) {
    x <- mt[i - 1]
    x <- x - x %% 4 + bitwXor(as.integer(x %% 4), as.integer(x %/% 2^30))   # x ^ (x >> 30)
    mt[i] <- (mul32(1812433253, x) + (i - 1)) %% 2^32
  }
  mt
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(1)                                             # creates .Random.seed with the right kind code
mt <- init_genrand(42)
.Random.seed <- c(.Random.seed[1], 624L, as.integer(ifelse(mt >= 2^31, mt - 2^32, mt)))   # mti = 624

u53 <- function(n) {               # NumPy's random_sample()
  y <- round(runif(2 * n) * 2^32)
  a <- y[c(TRUE, FALSE)] %/% 32; b <- y[c(FALSE, TRUE)] %/% 64
  (a * 67108864 + b) / 9007199254740992
}
cache <- NULL
gauss <- function() {              # NumPy's legacy polar Box-Muller with a cached second value
  if (!is.null(cache)) { g <- cache; cache <<- NULL; return(g) }
  repeat {
    x1 <- 2 * u53(1) - 1; x2 <- 2 * u53(1) - 1
    r2 <- x1 * x1 + x2 * x2
    if (r2 < 1 && r2 != 0) break
  }
  f <- sqrt(-2 * log(r2) / r2)
  cache <<- f * x1
  f * x2
}
np_normal <- function(mean, sd, n) mean + sd * vapply(seq_len(n), function(i) gauss(), 0)

# --- the generating recipe (same as replay.py) ------------------------------------------------
design <- expand.grid(n = c(0.5, 0.75, 1.0), f = c(0.2, 0.5, 0.8), t = c(10, 20, 30))[, 3:1]
t_eff <- c("10" = 0.6, "20" = 1.0, "30" = 1.4)
fe_eff <- c("0.2" = 0.6, "0.5" = 1.4, "0.8" = 1.4)
n_eff <- c("0.5" = 1.1, "0.75" = 0.9, "1" = 0.7)
synergy <- ifelse(design$t == 30 & design$f >= 0.5, 1.25, 1)
expected <- (1 / 1.5) * t_eff[as.character(design$t)] * fe_eff[as.character(design$f)] *
  n_eff[as.character(design$n)] * synergy

pre <- np_normal(1.5e7, 1.5e6, 27)        # stream positions 0-26
noise <- np_normal(1, 0.08, 27)           # stream positions 27-53
growth <- expected * noise
post <- pre * growth

sci3 <- function(v) {                     # 3 significant figures, as printed: "1.57e7"
  s <- sprintf("%.2e", v); paste0(substr(s, 1, 4), "e", as.integer(substring(s, 6)))
}
ok <- c(sum(d[["Pre-Culture Abundances (Copies/g)"]] == sci3(pre)),
        sum(d[["Post-Culture Abundances (Copies/g)"]] == sci3(post)),
        sum(d[["Multiple Growth"]] == sprintf("%.2f", growth)))
cat(sprintf("Pre-Culture Abundances: %d of 27\nPost-Culture Abundances: %d of 27\nMultiple Growth: %d of 27\n",
            ok[1], ok[2], ok[3]))
cat(sprintf("\n%d of 81 published Table 2 cells reproduced exactly in R (NumPy's seed-42 stream, rebuilt by hand).\n",
            sum(ok)))
quit(status = if (sum(ok) == 81) 0 else 1)
