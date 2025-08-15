


RandomPlateArray.f <- function(n = 3, evenWellAssays = TRUE) {
    # Calculate the number of filled slots excluding the 6 extra slots
  s <- floor(90 / n)
  blank <- 90 - (s * n)
  x <- c(rep_len(1:n, (s * n)), rep_len("blank", blank))
  
  # Calculate the number of wells for RNA, flow, and biomass
  if (evenWellAssays == TRUE) {
    no.wells <- floor(s / 3)
  }
  
  # Ensure the sample size does not exceed the length of x
sample_size <- min(95, length(x))
  
  # Generate a matrix with 96 slots
  y <- matrix(NA, nrow = 8, ncol = 12)
  
  # Fill the matrix with the 90 samples plus 5 blanks
  y[1:sample_size] <- sample(x, size = sample_size, replace = FALSE)
  
  # Place "OW" in the last slot
  y[8, 12] <- "OW"
  
  # Shuffle the matrix excluding the "OW" slot
  y_flat <- as.vector(y)
  y_flat_no_ow <- y_flat[1:95]
  y_flat_no_ow <- sample(y_flat_no_ow, length(y_flat_no_ow), replace = FALSE)
  y[1:95] <- y_flat_no_ow
  
  colnames(y) <- c(1:12)
  rownames(y) <- c("A", "B", "C", "D", "E", "F", "G", "H")
  
  print("Member Well assignments. H12 is always an open well (OpenWell)")
  print(y)
  
  u <- as.factor(c(1:n))
  
  # Randomly sample y for wells to pull for each of the assays
  out <- NULL
  for (i in 1:length(u)) {
    # Subset each isolate's dataset to include matrix indices
    w <- which(y == u[i], arr.ind = TRUE)
    
    assayset <- c(rep(c("RNA"), ((no.wells * n + 2) / 2)), rep(c("BIOMASS"), ((no.wells * n) / 3)), rep(c("FLOW CYTO."), ((no.wells * n) / 6)))
    z <- dim(w)[1] - length(assayset)
    z2 <- rep("none", z)
    assayset2 <- c(assayset, z2)
    
    # Randomly sample the isolate dataset
    assayset3 <- sample(assayset2, dim(w)[1], replace = FALSE)
    
    # Assign assay
    w2 <- cbind(u[i], w, assayset3)
    out <- rbind(out, w2)
  }
  
  colnames(out) <- c("isolate", "row", "col", "assayset3")
  
  # Reformat assays to match isolate map
  assay.mat <- y
  for (j in 1:nrow(out)) {
    assay.mat[as.numeric(out[j, 2]), as.numeric(out[j, 3])] <- out[j, 4]
  }
  
  print("Assay well assignments")
  print(assay.mat)
  
  return(list(y, assay.mat))
}

# How to use this script:
# Navigate to the working directory where the script is.
# load(RandomPlateArray.f)
r <- RandomPlateArray.f(n = 6)

