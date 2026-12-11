library(Rfast)
library(copula)
library(naniar) # Little's mcar_test
library(missMethods)
library(PKLMtest) # PKLM
library(MissMech)  # Jamshidian-Jalal

# ==============================================================================
# 1. GLOBAL SIMULATION PARAMETERS
# ==============================================================================
N        <- 1000       # Number of simulation iterations
n_sample <- 600        # Sample size per iteration 
d        <- 5          # 2X3Y: 2 fully observed + 3 incomplete columns
alpha    <- 0.05       # Significance level for type I error evaluation

# Sequence of missingness rates to evaluate
#  cs <- seq(0.03, 0.3, 0.03)
 cs <- c(0.03, 0.06, 0.12, 0.18, 0.24, 0.30)

# ==============================================================================
# 2. DATA CONFIGURATION STAGE (UNCOMMENT ONE DISTRIBUTIONAL BLOCK)
# ==============================================================================

### ---- Block A: Multivariate Normal (Identity / Independent) ----
 sgma <- diag(d)
 mu_vec <- rep(0, d)

### ---- Block B: Multivariate Normal (Compound Symmetry / Correlated) ----
# J    <- matrix(1, nrow = d, ncol = d)
# I    <- diag(d)
# sgma <- 0.5 * I + 0.5 * J
# mu_vec <- rep(1, d)

### ---- Block C: Non-Normal Data via Clayton Copula (Chi-Square Margins) ----
#cp5  <- claytonCopula(param = 1, dim = 5)
#pom5 <- mvdc(
#  copula   = cp5,
#  margins  = rep("chisq", 5),
#  paramMargins = rep(list(list(df = 4)), 5)
#)

# ==============================================================================
# 3. STORAGE INITIALIZATION
# ==============================================================================
powsA       <- rep(0, length(cs)) # Aleksić's MCAR test
powsL       <- rep(0, length(cs)) # Little's MCAR test
powsP       <- rep(NA_real_, length(cs)) # PKLM
powsJJ      <- rep(NA_real_, length(cs)) # Jamshidian-Jalal
failedP     <- rep(0, length(cs)) # PKLM failures
failedJJ    <- rep(0, length(cs)) # Jamshidian-Jalal failures

# ==============================================================================
# 4. SIMULATION EXECUTION LOOP
# ==============================================================================
set.seed(123)
for (c in 1:length(cs)) {
  powA  <- 0
  powL  <- 0
  powP  <- 0
  powJJ <- 0
  validP  <- 0
  validJJ <- 0
  
  current_prob <- cs[c]
  
  for (i in 1:N) {
    
    # --------------------------------------------------------------------------
    # Step 4a: Generate Raw Complete Data (Match with Section 2)
    # --------------------------------------------------------------------------
    # XY <- rmvnorm(n_sample, mu = mu_vec, sigma = sgma)
    # XY <- rMvdc(n_sample, pom5)
     XY <- rmvt(n_sample, mu=mu_vec, sigma = sgma, v = 2)
    
    # --------------------------------------------------------------------------
    # Step 4b: Inject Missingness (UNCOMMENT EXACTLY ONE SCENARIO)
    # --------------------------------------------------------------------------
    
    ## === SCENARIO 1: MISSING COMPLETELY AT RANDOM (MCAR) ===
    # XY <- delete_MCAR(XY, p = current_prob, cols_mis = c(3,4,5))
    
    ## === SCENARIO 2: MISSING AT RANDOM - RANK BASED (MAR-RANK) ===
    # XY <- delete_MAR_rank(XY, p = current_prob, cols_mis = c(3,4,5), cols_ctrl = c(1,2,1))
    
    ## === SCENARIO 3: MISSING AT RANDOM - VALUE DRIVEN (MAR-1-TO-X) ===
    # XY <- delete_MAR_1_to_x(XY, p = current_prob, cols_mis = c(3,4,5), cols_ctrl = c(1,2,1), x = 9)
    
    ## === SCENARIO 4: MISSING NOT AT RANDOM (MNAR) ===
      XY <- delete_MNAR_censoring(XY, p = current_prob, cols_mis = c(3,4,5), where = "upper")
    
    # --------------------------------------------------------------------------
    # Step 4c: Hypothesis Testing and Type I Error Evaluation
    # --------------------------------------------------------------------------
    # 1. Aleksić's MCAR test (Theorem 2) - unchanged
    if (mcar_covariance_test(XY)$p.value < alpha) {
      powA <- powA + 1
    }
    
    # 2. Little's MCAR test - unchanged
    if (mcar_test(data.frame(XY))$p.value < alpha) {
      powL <- powL + 1
    }
    
    # 3. PKLM: 100 projections, 200 trees, 30 permutations
    pP <- tryCatch(
      PKLMtest::PKLMtest(as.matrix(XY),
                         num.proj = 100,
                         num.trees.per.proj = 200,
                         nrep = 30)[1],
      error = function(e) NA_real_
    )
    if (length(pP) == 1 && is.finite(pP)) {
      validP <- validP + 1
      if (pP < alpha)
        powP <- powP + 1
    }
    
    # 4. Jamshidian-Jalal: nonparametric test, Dist.Free imputation
    # One imputation;
    pJJ <- tryCatch(
      MissMech::TestMCARNormality(
        data = XY,
        method = "Nonparametric",
        imputation.method = "Dist.Free",
        imputation.number = 1,
        del.lesscases = 3,
        seed = NA
      )$pnormality[1],
      error = function(e) NA_real_
    )
    if (length(pJJ) == 1 && is.finite(pJJ)) {
      validJJ <- validJJ + 1
      if (pJJ < alpha)
        powJJ <- powJJ + 1
    }
    
    # Console progress tracker
    if (i %% 10 == 0) {
      cat(sprintf("Prob Rate: %.2f | Iteration: %d / %d\n", current_prob, i, N))
    }
  }
  
  # Calculate empirical type I error rates for the current missingness probability
  powsA[c]    <- powA / N
  powsL[c]    <- powL / N
  powsP[c]    <- if (validP > 0) powP / validP else NA_real_
  powsJJ[c]   <- if (validJJ > 0) powJJ / validJJ else NA_real_
  failedP[c]  <- N - validP
  failedJJ[c] <- N - validJJ
}

# ==============================================================================
# 5. DATA COMPILATION & SAVE
# ==============================================================================
df <- data.frame(
  prob      = cs,
  powsLittle = powsL,
  powsNew    = powsA,
  powsPKLM   = powsP,
  powsJJ     = powsJJ,
  failedPKLM = failedP,
  failedJJ   = failedJJ
)

print(df)
View(df)

# Dynamic filename suggestion based on your configurations
 saveRDS (df, file= "2X3Y_MNAR_studentova_n600_N1000.rds")