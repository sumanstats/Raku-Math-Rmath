# Independent oracle: run with an actual R 4.6.2 runtime.
stopifnot(as.character(getRversion()) == "4.6.2")
kinds <- c("Wichmann-Hill", "Marsaglia-Multicarry", "Super-Duper",
           "Mersenne-Twister", "Knuth-TAOCP", "Knuth-TAOCP-2002", "L'Ecuyer-CMRG")
normals <- c("Inversion", "Box-Muller", "Ahrens-Dieter",
             "Kinderman-Ramage", "Buggy Kinderman-Ramage")
cat("# R 4.6.2 RNG reference: kind, normal, draws, integer state\n")
for (kind in kinds) for (normal in normals) {
    suppressWarnings(RNGkind(kind, normal, sample.kind="Rejection"))
    set.seed(42)
    values <- c(runif(4), rnorm(5), rgamma(3,shape=2), rpois(3,lambda=2))
    cat(paste(kind,normal,paste(sprintf("%.17g",values),collapse=","),
              paste(.Random.seed,collapse=","),sep="\t"),"\n",sep="")
}
