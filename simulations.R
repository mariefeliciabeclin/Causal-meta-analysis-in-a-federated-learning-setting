# =============================================================================
# Causal meta-analysis and heterogeneity assessment in a federated learning setting
# Reproducible Monte Carlo simulations and overlap diagnostics (Sections 2--4).
# =============================================================================
# Run: Rscript simulations_article_GRF.R
# Smoke test: SIM_B=2 SIM_TREES=50 SIM_WORKERS=1 Rscript simulations_article_GRF.R
# In RStudio: Sys.setenv(SIM_B="2", SIM_TREES="50", SIM_WORKERS="1"); source("simulations_article_GRF.R")
# Dependencies: install.packages(c("grf", "nnet", "future.apply", "parallelly"))
# This script emulates federated estimating equations using pooled simulated data.
# GRF and multinomial regression are fitted centrally, as in the original scripts;
# it is not an implementation of a distributed forest-training protocol.
# All comments, outputs and file names are in English.
# The main analysis uses prespecified uniform aggregation weights, as stated in
# the current manuscript. A secondary, sample-size-weighted analysis reproduces
# the weighting convention of the earlier R scripts, with replicate-specific truth.
# Scenario 2 one-stage estimates are descriptive only in the main manuscript:
# Assumption 5 fails. An auxiliary file retains performance relative to the pooled
# statistical functional for checking earlier simulation output, not a causal ATE.
# Do not run two processes against the same checkpoint directory simultaneously.

suppressPackageStartupMessages({
  library(grf); library(nnet); library(future.apply)
})
env_int <- function(key, default) {
  x <- as.integer(Sys.getenv(key, as.character(default)))
  if (is.na(x) || x < 1L) stop("Invalid setting: ", key)
  x
}
K <- 5L; n <- env_int("SIM_N", 12000L); B <- env_int("SIM_B", 2000L)
nfolds <- 2L; num.trees <- env_int("SIM_TREES", 1000L)
clip <- 1e-3; base_seed <- 1234L; chunk_size <- 50L
RUN_SCENARIOS <- trimws(strsplit(Sys.getenv("SIM_SCENARIOS", "S1_one,S1_two,S2_one,S2_two"), ",", fixed=TRUE)[[1]])
# Optional oracle runs use the known DGM nuisance functions, with no extra forests.
# They help distinguish finite-sample overlap issues from nuisance estimation error.
ORACLE_DIAGNOSTICS <- TRUE
workers <- env_int("SIM_WORKERS", max(1L, min(4L, as.integer(parallelly::availableCores()) - 1L)))
output_dir <- Sys.getenv("SIM_OUTPUT", "simulation_article_GRF_output")
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(base_seed)

# 1. Data-generating mechanism -----------------------------------------------
phi_nohet <- rep(1, K); phi_het <- c(-1.5, 0, 3, 1.2, 5)
beta_S <- rbind(matrix(rep(c(0.15, -1.5, -0.10, 1.5, 0.5), 3), 3, byrow = TRUE),
                matrix(rep(c(-0.15, 1.5, 0.10, 1.5, 0.5), 2), 2, byrow = TRUE))
clip01 <- function(x) pmin(pmax(x, clip), 1 - clip)

true_membership_prob <- function(L1, L2) {
  Z <- cbind(1, L1, L2, L1 * L2, L1^2)
  e <- exp(Z %*% t(beta_S)); p <- cbind(1, e) / (1 + rowSums(e))
  colnames(p) <- as.character(0:K); p
}
true_pi <- function(L1, L2) plogis(-0.8 + 0.5*L2 + 0.6*L1 + 2*L1*L2 + L1^2)
true_Qk <- function(a, L1, L2, phi_k) {
  plogis(-1 + 1.5*L2 + 2*L1 + phi_k*a + 4*L1*L2 + 3*L1^2 +
           4*a*L1^2 + 2.5*a*(L1 > 0 & L1 < 0.8))
}

# 2. Exact population truths by numerical integration ------------------------
# Since A is independent of S given L in both scenarios, the pooled functional
# uses nu_k(L) = P(S=k | L, S>0) for both treatment arms.
# It differs from the fixed-weight summary of site-specific effects in S2.
integrate_piecewise <- function(f) {
  bounds <- c(-1, 0, 0.8, 1)
  sum(vapply(seq_len(3L), function(i) integrate(f, bounds[i], bounds[i+1L],
      rel.tol = 1e-10, subdivisions = 1000L)$value, numeric(1)))
}
compute_true_values <- function(phi) {
  integrate_L <- function(fun) {
    sum(vapply(0:1, function(l2) 0.5 * integrate_piecewise(function(l1) {
      p <- true_membership_prob(l1, rep(l2, length(l1)))
      dnorm(l1)/(pnorm(1)-pnorm(-1)) * fun(l1, l2, p)
    }), numeric(1)))
  }
  p0 <- integrate_L(function(l1, l2, p) p[, 1L])
  psi_site <- vapply(seq_len(K), function(k) integrate_L(function(l1, l2, p) {
    p[, 1L] * (true_Qk(1,l1,l2,phi[k]) - true_Qk(0,l1,l2,phi[k]))
  }) / p0, numeric(1))
  psi_one <- integrate_L(function(l1,l2,p) {
    ps <- p[, -1L, drop = FALSE]; nu <- ps/rowSums(ps)
    delta <- vapply(seq_len(K), function(k) true_Qk(1,l1,l2,phi[k]) -
      true_Qk(0,l1,l2,phi[k]), numeric(length(l1)))
    p[, 1L] * rowSums(nu * matrix(delta, nrow = length(l1), ncol = K))
  }) / p0
  source_mass <- vapply(seq_len(K), function(k) integrate_L(function(l1,l2,p) p[,k+1L]), numeric(1))
  source_weights <- source_mass/sum(source_mass)
  weighted_reference <- sum(source_weights * psi_site)
  list(one_stage = psi_one, psi_site = psi_site, uniform_reference = mean(psi_site),
       tau2_uniform = mean((psi_site - mean(psi_site))^2), source_weights = source_weights,
       weighted_reference = weighted_reference,
       tau2_weighted = sum(source_weights*(psi_site-weighted_reference)^2))
}
Truth <- list(S1_one = compute_true_values(phi_nohet), S2_one = compute_true_values(phi_het))
Truth$S1_two <- Truth$S1_one; Truth$S2_two <- Truth$S2_one
stopifnot(abs(Truth$S1_one$one_stage - 0.35961297398) < 1e-8,
          abs(Truth$S2_one$one_stage - 0.30325644727) < 1e-8,
          abs(Truth$S2_one$uniform_reference - 0.34543637426) < 1e-8)


# 3. Data generation ------------------------------------
rtruncnorm01 <- function(n) {
  x <- numeric(0)
  while (length(x) < n) {
    z <- rnorm(ceiling((n-length(x))*1.6)); x <- c(x, z[abs(z) <= 1])
  }
  x[seq_len(n)]
}
generate_data <- function(n, phi) {
  L1 <- rtruncnorm01(n); L2 <- rbinom(n, 1, 0.5)
  P <- true_membership_prob(L1, L2); cumP <- P
  for (j in 2:ncol(P)) cumP[,j] <- cumP[,j-1L] + P[,j]
  S <- rowSums(cumP < runif(n)); A <- rbinom(n, 1, true_pi(L1,L2))
  Y <- rep(NA_real_, n); src <- S > 0
  Y[src] <- rbinom(sum(src), 1, true_Qk(A[src], L1[src], L2[src], phi[S[src]]))
  A[!src] <- NA
  Data <- data.frame(L1, L2, S, A, Y, L1L2 = L1*L2, L1sq = L1^2, Sf = factor(S, levels = 0:K))
  Data
}
make_folds <- function(S) {
  fold <- integer(length(S))
  for (s in 0:K) {
    ii <- which(S == s)
    if (length(ii)) fold[ii] <- sample(rep(seq_len(nfolds), length.out = length(ii)))
  }
  fold
}

# 4. Cross-fitted nuisance models ---------------------------------------------
# Match the original GRF implementation: correctly specified multinomial
# membership, site-local probability forests and pooled regression forests.
# The two-stage forest includes site indicators and treatment-by-site interactions.
X_two_stage <- function(L1, L2, A, S) {
  D <- outer(S, seq_len(K), "==") * 1
  colnames(D) <- paste0("S", seq_len(K)); AD <- D*A
  colnames(AD) <- paste0("A_S", seq_len(K))
  cbind(A = A, L1 = L1, L2 = L2, D, AD)
}
fit_nuisance <- function(Data, stage) {
  N <- nrow(Data); fold <- make_folds(Data$S); XL <- as.matrix(Data[,c("L1","L2")])
  omega <- matrix(NA_real_,N,K+1L,dimnames=list(NULL,as.character(0:K)))
  pi1 <- matrix(NA_real_,N,K); J <- if (stage == "one") 1L else K
  Q0 <- Q1 <- matrix(NA_real_,N,J)
  for (v in seq_len(nfolds)) {
    train <- fold != v; test <- fold == v
    mem <- nnet::multinom(Sf ~ L1+L2+L1L2+L1sq, data=Data[train,], trace=FALSE, MaxNWts=10000)
    if (mem$convergence != 0L) warning("Membership fit did not converge")
    omega[test,] <- predict(mem,newdata=Data[test,],type="probs")[,as.character(0:K),drop=FALSE]
    for (k in seq_len(K)) {
      trk <- train & Data$S == k
      stopifnot(length(unique(Data$A[trk])) == 2L)
      pf <- grf::probability_forest(XL[trk,,drop=FALSE],factor(Data$A[trk],levels=0:1),
        num.trees=num.trees,honesty=TRUE,num.threads=1)
      pr <- predict(pf,newdata=XL[test,,drop=FALSE],num.threads=1)$predictions
      pi1[test,k] <- if (is.null(dim(pr))) as.numeric(pr) else as.numeric(pr[,ncol(pr)])
    }
    src <- train & Data$S > 0
    X <- if (stage == "one") cbind(A=Data$A[src],L1=Data$L1[src],L2=Data$L2[src]) else
      X_two_stage(Data$L1[src],Data$L2[src],Data$A[src],Data$S[src])
    Qfit <- grf::regression_forest(X,Data$Y[src],num.trees=num.trees,honesty=TRUE,num.threads=1)
    for (k in seq_len(J)) {
      if (stage == "one") {
        X0 <- cbind(A=0,L1=Data$L1[test],L2=Data$L2[test]); X1 <- X0; X1[,"A"] <- 1
      } else {
        X0 <- X_two_stage(Data$L1[test],Data$L2[test],rep(0,sum(test)),rep(k,sum(test)))
        X1 <- X_two_stage(Data$L1[test],Data$L2[test],rep(1,sum(test)),rep(k,sum(test)))
      }
      Q0[test,k] <- predict(Qfit,newdata=X0,num.threads=1)$predictions
      Q1[test,k] <- predict(Qfit,newdata=X1,num.threads=1)$predictions
    }
  }
  omega <- pmax(omega,1e-10); omega <- omega/rowSums(omega)
  stopifnot(all(is.finite(omega)),all(is.finite(pi1)),all(is.finite(Q0)),all(is.finite(Q1)))
  list(omega=omega,pi1=clip01(pi1),pi_raw=pi1,Q0=clip01(Q0),Q1=clip01(Q1))
}
true_nuisance <- function(Data, phi, stage) {
  omega <- true_membership_prob(Data$L1,Data$L2)
  pi1 <- matrix(true_pi(Data$L1,Data$L2),nrow(Data),K)
  Q0 <- sapply(phi,function(f) true_Qk(0,Data$L1,Data$L2,f))
  Q1 <- sapply(phi,function(f) true_Qk(1,Data$L1,Data$L2,f))
  if (stage == "one") {
    nu <- omega[,-1,drop=FALSE]/rowSums(omega[,-1,drop=FALSE])
    Q0 <- matrix(rowSums(nu*Q0),ncol=1); Q1 <- matrix(rowSums(nu*Q1),ncol=1)
  }
  list(omega=omega,pi1=pi1,pi_raw=pi1,Q0=Q0,Q1=Q1)
}

# 5. Logistic targeting (separate fluctuation for each treatment arm) ---------
fit_epsilon <- function(y, q, h) {
  stopifnot(length(y) > 0L, all(is.finite(y)), all(is.finite(q)), all(is.finite(h)), all(h > 0))
  if (all(y == 0)) return(-Inf)
  if (all(y == 1)) return(Inf)
  scale_h <- max(h); hs <- h/scale_h; offset <- qlogis(q)
  score <- function(b) sum(hs * (y - plogis(offset + b*hs)))
  if (abs(score(0)) < 1e-10) return(0)
  bound <- 1
  while ((score(-bound) < 0 || score(bound) > 0) && bound < 2^60) bound <- 2*bound
  uniroot(score, c(-bound,bound), tol = 1e-10)$root / scale_h
}
update_Q <- function(q, h, eps) plogis(qlogis(q) + eps*h)

# 6. One-step, TMLE and influence functions -----------------------------------
# Same clever covariates and variance estimator as in the original scripts.
# Denominator clipping is applied at 0.001 in the main analysis. Oracle runs
# use exact probabilities and no denominator clipping, to show intrinsic overlap.
get_den <- function(nuis, k, a) {
  pa <- if (a == 1) nuis$pi1 else 1-nuis$pi1
  if (k == 0L) rowSums(nuis$omega[,-1,drop=FALSE]*pa) else nuis$omega[,k+1L]*pa[,k]
}
get_h <- function(nuis,k,a,oracle=FALSE) nuis$omega[,1L]/pmax(get_den(nuis,k,a),if (oracle) .Machine$double.eps else clip)
fit_effect <- function(Data,nuis,k,oracle=FALSE) {
  N <- nrow(Data); target <- Data$S == 0; n0 <- sum(target); p0 <- n0/N
  source <- if (k == 0L) Data$S > 0 else Data$S == k
  j <- if (k == 0L) 1L else k
  Q0 <- nuis$Q0[,j]; Q1 <- nuis$Q1[,j]
  i0 <- which(source & Data$A == 0); i1 <- which(source & Data$A == 1)
  h0 <- get_h(nuis,k,0,oracle); h1 <- get_h(nuis,k,1,oracle)
  residual <- function(q0,q1) {
    d <- numeric(N); d[i0] <- -h0[i0]*(Data$Y[i0]-q0[i0]); d[i1] <- h1[i1]*(Data$Y[i1]-q1[i1]); d
  }
  influence <- function(q0,q1,psi) {
    d <- residual(q0,q1)/p0; d[target] <- (q1[target]-q0[target]-psi)/p0; d
  }
  psi_OS <- mean(Q1[target]-Q0[target])+sum(residual(Q0,Q1))/n0
  D_OS <- influence(Q0,Q1,psi_OS)
  eps0 <- fit_epsilon(Data$Y[i0],Q0[i0],h0[i0]); eps1 <- fit_epsilon(Data$Y[i1],Q1[i1],h1[i1])
  Q0s <- update_Q(Q0,h0,eps0); Q1s <- update_Q(Q1,h1,eps1)
  psi_TMLE <- mean(Q1s[target]-Q0s[target]); D_TMLE <- influence(Q0s,Q1s,psi_TMLE)
  score <- max(abs(sum(h0[i0]*(Data$Y[i0]-Q0s[i0]))),abs(sum(h1[i1]*(Data$Y[i1]-Q1s[i1]))))
  list(psi=c(psi_OS,psi_TMLE),D=cbind(D_OS,D_TMLE),eps=c(eps0,eps1),score=score)
}
heterogeneity_stats <- function(psi,V,w) {
  Aw <- diag(w)-tcrossprod(w)
  observed <- sum(w*(psi-sum(w*psi))^2); noise <- max(0,sum(diag(Aw%*%V)))
  tau2 <- max(0,observed-noise)
  c(tau2=tau2,I2=if (tau2+noise > 0) 100*tau2/(tau2+noise) else 0)
}
# Influence-function tail metrics diagnose variance concentration and instability.
if_metrics <- function(d,target) {
  d2 <- d^2; total <- sum(d2)
  c(IF_mean=mean(d), IF_max=max(abs(d)), IF_q99=unname(quantile(abs(d),0.99)),
    IF_top1_share=if (total>0) sum(head(sort(d2,decreasing=TRUE),max(1,ceiling(.01*length(d)))))/total else NA_real_,
    IF_source_variance_share=if (total>0) sum(d2[!target])/total else NA_real_)
}
make_row <- function(method,estimand,weighting,estimate,Vhat,truth,tau2=NA_real_,
                     tau_truth=NA_real_,I2=NA_real_,eps0=NA_real_,eps1=NA_real_,score=NA_real_,d,target) {
  data.frame(Method=method,Estimand=estimand,Weighting=weighting,Estimate=estimate,Vhat=Vhat,
    Truth=truth,tau2=tau2,Truth_tau2=tau_truth,I2=I2,eps0=eps0,eps1=eps1,Targeting_score=score,
    as.list(if_metrics(d,target)),check.names=FALSE)
}
estimate_stage <- function(Data,nuis,stage,truth,oracle=FALSE) {
  N <- nrow(Data); target <- Data$S==0; methods <- c("OS","TMLE")
  ks <- if (stage=="one") 0L else seq_len(K)
  eff <- lapply(ks,function(k) fit_effect(Data,nuis,k,oracle))
  rows <- list(); covariances <- list(); index <- 0L
  for (m in 1:2) {
    method <- paste0(methods[m],if (oracle) "-Oracle" else "-GRF")
    psi <- vapply(eff,function(x) x$psi[m],numeric(1))
    D <- do.call(cbind,lapply(eff,function(x) x$D[,m])); V <- crossprod(D)/N^2
    for (j in seq_along(ks)) {
      k <- ks[j]; index <- index+1L
      rows[[index]] <- make_row(method,if (k==0L) "one-stage" else paste0("psi_0,",k),"none",psi[j],V[j,j],
        if (k==0L) truth$one_stage else truth$psi_site[k],
        eps0=if (m==2L) eff[[j]]$eps[1] else NA_real_,eps1=if (m==2L) eff[[j]]$eps[2] else NA_real_,
        score=if (m==2L) eff[[j]]$score else NA_real_,d=D[,j],target=target)
    }
    if (stage=="two") {
      covariances[[method]] <- V
      nk <- tabulate(Data$S[Data$S>0],nbins=K)
      for (weighting in c("uniform","sample_size")) {
        w <- if (weighting=="uniform") rep(1/K,K) else nk/sum(nk)
        # The legacy weighted target is conditional on the realized source counts.
        # The covariance formula treats these weights as fixed within a replicate.
        # It is not inference for a fixed population-limit sample-size target.
        true_mean <- sum(w*truth$psi_site); true_tau <- sum(w*(truth$psi_site-true_mean)^2)
        H <- heterogeneity_stats(psi,V,w); index <- index+1L
        rows[[index]] <- make_row(method,"aggregate",weighting,sum(w*psi),drop(t(w)%*%V%*%w),true_mean,
          tau2=H[["tau2"]],tau_truth=true_tau,I2=H[["I2"]],d=drop(D%*%w),target=target)
      }
    }
  }
  list(raw=do.call(rbind,rows),covariance=covariances)
}

# 7. Positivity, covariate balance and nuisance diagnostics ---------------------
# Population positivity is not literally violated in this DGM: true probabilities
# are strictly positive on bounded support. Practical overlap can still be poor.
# Evaluate positivity on TARGET covariates, not merely the observed source sample.
# Compare true and cross-fitted probabilities, and separate treatment positivity
# from membership positivity and their joint contribution P(S=k,A=a|L).
q <- function(x,p) unname(quantile(x,p,na.rm=TRUE))
ess <- function(w) if (length(w) && sum(w^2)>0) sum(w)^2/sum(w^2) else NA_real_
weighted_mean <- function(x,w) sum(x*w)/sum(w)
# Standardized differences use the same target SD before and after weighting.
# This is a fixed reference scale, including for binary covariates.
balance_features <- function(Data) cbind(L1=Data$L1,L2=Data$L2,L1L2=Data$L1L2,L1sq=Data$L1sq,
  L1_interval=as.numeric(Data$L1>0 & Data$L1<0.8))
positivity_diagnostics <- function(Data,nuis,oracle_nuis,stage) {
  target <- Data$S==0; X <- balance_features(Data); ref <- colMeans(X[target,,drop=FALSE])
  sdref <- apply(X[target,,drop=FALSE],2,sd); sdref[sdref==0] <- NA_real_
  rows <- list(); balance <- list(); strata <- list(); counter <- 0L
  for (k in if (stage=="one") 0L else seq_len(K)) {
    source <- if (k==0L) Data$S>0 else Data$S==k
    j <- if (k==0L) 1L else k
    for (a in 0:1) {
      ia <- which(source & Data$A==a); counter <- counter+1L
      den <- get_den(nuis,k,a); den_true <- get_den(oracle_nuis,k,a)
      omega_k <- if (k==0L) 1-nuis$omega[,1] else nuis$omega[,k+1L]
      omega_true <- if (k==0L) 1-oracle_nuis$omega[,1] else oracle_nuis$omega[,k+1L]
      pi_a <- den/omega_k; pi_true <- den_true/omega_true
      h <- get_h(nuis,k,a); ht <- get_h(oracle_nuis,k,a,TRUE)
      w <- h[ia]; wt <- ht[ia]
      Qhat <- if (a==0L) nuis$Q0[,j] else nuis$Q1[,j]
      Qtrue <- if (a==0L) oracle_nuis$Q0[,j] else oracle_nuis$Q1[,j]
      rows[[counter]] <- data.frame(Site=k,Arm=a,N_source=sum(source),N_arm=length(ia),N_target=sum(target),
        Target_omega_min=min(omega_k[target]),Target_omega_q01=q(omega_k[target],.01),
        Target_omega_q05=q(omega_k[target],.05),True_target_omega_q01=q(omega_true[target],.01),
        Target_pi_min=min(pi_a[target]),Target_pi_q01=q(pi_a[target],.01),Target_pi_q05=q(pi_a[target],.05),
        True_target_pi_q01=q(pi_true[target],.01),Target_pi_below_005=mean(pi_a[target]<.05),
        True_target_pi_below_005=mean(pi_true[target]<.05),
        Target_joint_min=min(den[target]),Target_joint_q01=q(den[target],.01),Target_joint_q05=q(den[target],.05),
        True_target_joint_min=min(den_true[target]),True_target_joint_q01=q(den_true[target],.01),
        True_target_joint_q05=q(den_true[target],.05),Target_joint_below_001=mean(den[target]<.01),
        True_target_joint_below_001=mean(den_true[target]<.01),Target_den_clipped=mean(den[target]<clip),
        Source_den_clipped=mean(den[ia]<clip),Target_h_q99=q(h[target],.99),Target_h_max=max(h[target]),
        True_target_h_q99=q(ht[target],.99),True_target_h_max=max(ht[target]),
        Source_h_mean=mean(w),Source_h_q95=q(w,.95),Source_h_q99=q(w,.99),Source_h_max=max(w),
        True_source_h_q99=q(wt,.99),True_source_h_max=max(wt),ESS=ess(w),ESS_fraction=ess(w)/length(w),
        True_ESS=ess(wt),True_ESS_fraction=ess(wt)/length(wt),Weight_CV=sd(w)/mean(w),
        Weight_top1_share=sum(head(sort(w,decreasing=TRUE),max(1,ceiling(.01*length(w)))))/sum(w),
        Weighted_count_over_target=sum(w)/sum(target),Omega_RMSE_target=sqrt(mean((omega_k[target]-omega_true[target])^2)),
        Pi_RMSE_target=sqrt(mean((pi_a[target]-pi_true[target])^2)),
        Q_RMSE_target=sqrt(mean((Qhat[target]-Qtrue[target])^2)),Q_bias_target=mean(Qhat[target]-Qtrue[target]),
        Q_RMSE_source=sqrt(mean((Qhat[ia]-Qtrue[ia])^2)),Q_bias_source=mean(Qhat[ia]-Qtrue[ia]))
      # Both treatment arms are transported to the same target covariate distribution.
      # Unweighted and weighted SMDs reveal imbalance, including nonlinear terms.
      before <- (colMeans(X[ia,,drop=FALSE])-ref)/sdref
      after <- (colSums(X[ia,,drop=FALSE]*w)/sum(w)-ref)/sdref
      after_true <- (colSums(X[ia,,drop=FALSE]*wt)/sum(wt)-ref)/sdref
      balance[[counter]] <- data.frame(Site=k,Arm=a,Covariate=colnames(X),SMD_before=as.numeric(before),
        SMD_after=as.numeric(after),SMD_oracle=as.numeric(after_true))
      # Fixed L1 bins crossed with L2: local lack of support can be hidden by SMDs.
      bin <- cut(Data$L1,breaks=seq(-1,1,by=.2),include.lowest=TRUE)
      group <- interaction(bin,factor(Data$L2,levels=0:1),drop=FALSE)
      lev <- levels(group); tar_count <- tabulate(as.integer(group[target]),nbins=length(lev))
      arm_count <- tabulate(as.integer(group[ia]),nbins=length(lev))
      strata[[counter]] <- data.frame(Site=k,Arm=a,Stratum=lev,N_target=tar_count,N_arm=arm_count,
        Target_share=tar_count/sum(tar_count),Arm_share=arm_count/sum(arm_count),
        Empty_source_cell=as.integer(tar_count>0 & arm_count==0))
      rows[[counter]]$Target_mass_empty_cells <- sum(tar_count[arm_count==0])/sum(tar_count)
      rows[[counter]]$Max_abs_SMD_before <- max(abs(before),na.rm=TRUE)
      rows[[counter]]$Max_abs_SMD_after <- max(abs(after),na.rm=TRUE)
      rows[[counter]]$Max_abs_SMD_oracle <- max(abs(after_true),na.rm=TRUE)
    }
  }
  list(overlap=do.call(rbind,rows),balance=do.call(rbind,balance),strata=do.call(rbind,strata))
}

# 8. Population-level overlap benchmark (no Monte Carlo error) -----------------
# For a source/arm with joint probability d(L) and transport weight h(L),
# the asymptotic ESS per total observation is E[d h]^2 / E[d h^2].
# Dividing by E[d] gives ESS as a fraction of that source/arm sample size.
# This benchmark isolates the intrinsic geometry of the DGM from fitted models.
population_overlap <- function() {
  EL <- function(fun) sum(vapply(0:1,function(l2) .5*integrate_piecewise(function(l1) {
    om <- true_membership_prob(l1,rep(l2,length(l1))); pi <- true_pi(l1,l2)
    dnorm(l1)/(pnorm(1)-pnorm(-1))*fun(l1,l2,om,pi)
  }),numeric(1)))
  p0 <- EL(function(l1,l2,om,pi) om[,1]); out <- list(); i <- 0L
  for (k in 0:K) for (a in 0:1) {
    den <- function(om,pi) (if (k==0L) 1-om[,1] else om[,k+1L])*(if (a==1L) pi else 1-pi)
    mass <- EL(function(l1,l2,om,pi) den(om,pi))
    m2 <- EL(function(l1,l2,om,pi) om[,1]^2/den(om,pi))
    # Integration over a dense grid provides numerical support minima and maxima.
    grid <- expand.grid(L1=seq(-1,1,length.out=20001),L2=0:1)
    om <- true_membership_prob(grid$L1,grid$L2); pi <- true_pi(grid$L1,grid$L2)
    d <- den(om,pi); h <- om[,1]/d; i <- i+1L
    out[[i]] <- data.frame(Site=k,Arm=a,Expected_n_arm=n*mass,Expected_n_target=n*p0,
      Population_ESS_approx=n*p0^2/m2,Population_ESS_fraction=p0^2/(m2*mass),
      Joint_probability_min=min(d),Joint_probability_max=max(d),Transport_weight_max=max(h))
  }
  do.call(rbind,out)
}

# 9. Monte Carlo repetition --------------------------------------------------
# Deterministic seed per replicate, as in the earlier GRF scripts. Matched seeds
# give the same baseline data across scenarios/stages; only the outcome DGM varies.
# Store diagnostics at the replicate level, not the participant level.
one_rep <- function(rep_id,scenario) {
  set.seed(base_seed+rep_id)
  stage <- if (endsWith(scenario,"_one")) "one" else "two"
  phi <- if (startsWith(scenario,"S1")) phi_nohet else phi_het
  truth <- Truth[[scenario]]
  Data <- generate_data(n,phi); nuis <- fit_nuisance(Data,stage)
  oracle_nuis <- true_nuisance(Data,phi,stage)
  main <- estimate_stage(Data,nuis,stage,truth)
  diagnostics <- positivity_diagnostics(Data,nuis,oracle_nuis,stage)
  raw <- main$raw; covariance <- main$covariance
  if (ORACLE_DIAGNOSTICS) {
    oracle <- estimate_stage(Data,oracle_nuis,stage,truth,oracle=TRUE)
    raw <- rbind(raw,oracle$raw); covariance <- c(covariance,oracle$covariance)
  }
  # The supplementary one-stage S2 file may report statistical-functional metrics.
  # These are deliberately excluded from the causal performance table.
  raw$Causal_estimand_in_article <- scenario != "S2_one"
  raw$rep <- rep_id; raw$Scenario <- scenario
  add_id <- function(d) {d$rep <- rep_id; d$Scenario <- scenario; d}
  cov_rows <- lapply(names(covariance),function(m) {
    V <- covariance[[m]]; ids <- expand.grid(Site_i=seq_len(K),Site_j=seq_len(K))
    add_id(data.frame(Method=m,ids,Covariance=as.vector(V)))
  })
  list(raw=raw,overlap=add_id(diagnostics$overlap),balance=add_id(diagnostics$balance),
       strata=add_id(diagnostics$strata),covariance=if (length(cov_rows)) do.call(rbind,cov_rows) else NULL)
}

# 10. Monte Carlo summaries --------------------------------------------------
mean_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE)
q_na <- function(x,p) if (all(is.na(x))) NA_real_ else q(x,p)
split_apply <- function(d,by,fun) {
  if (is.null(d)||!nrow(d)) return(NULL)
  z <- do.call(rbind,lapply(split(d,d[by],drop=TRUE),fun)); rownames(z) <- NULL; z
}
summarize_simulation <- function(raw) {
  split_apply(raw,c("Scenario","Estimand","Method","Weighting"),function(d) {
    se <- sqrt(d$Vhat); error <- d$Estimate-d$Truth; Nrep <- nrow(d)
    covered <- abs(error)<=qnorm(.975)*se; cv <- mean(covered); emp <- var(d$Estimate)
    data.frame(d[1,c("Scenario","Estimand","Method","Weighting","Causal_estimand_in_article")],
      Nrep=Nrep,Mean_truth=mean(d$Truth),Mean_estimate=mean(d$Estimate),
      Signed_bias=mean(error),Absolute_bias=abs(mean(error)),MCSE_bias=sd(error)/sqrt(Nrep),
      Empirical_variance=emp,Empirical_error_variance=var(error),Mean_Vhat=mean(d$Vhat),
      Vhat_over_EmpVar=mean(d$Vhat)/emp,Vhat_over_ErrorVar=mean(d$Vhat)/var(error),
      Coverage=cv,MCSE_coverage=sqrt(cv*(1-cv)/Nrep),Mean_tau2=mean_na(d$tau2),
      Mean_true_tau2=mean_na(d$Truth_tau2),Mean_I2=mean_na(d$I2),
      Mean_targeting_score=mean_na(d$Targeting_score),Mean_abs_eps0=mean_na(abs(d$eps0)),
      Mean_abs_eps1=mean_na(abs(d$eps1)),Mean_IF_top1_share=mean_na(d$IF_top1_share),
      Mean_IF_source_variance_share=mean_na(d$IF_source_variance_share),
      Mean_IF_max=mean_na(d$IF_max),Mean_IF_q99=mean_na(d$IF_q99))
  })
}
summarize_overlap <- function(d) {
  keys <- c("Scenario","Site","Arm"); cols <- setdiff(names(d),c(keys,"rep"))
  split_apply(d,keys,function(x) {
    metrics <- lapply(x[cols],mean_na); names(metrics) <- paste0("Mean_",cols)
    data.frame(x[1,keys],Nrep=nrow(x),as.data.frame(metrics),
      ESS_q05=q_na(x$ESS,.05),ESS_q50=q_na(x$ESS,.5),ESS_fraction_q05=q_na(x$ESS_fraction,.05),
      Source_h_max_q95=q_na(x$Source_h_max,.95),Target_joint_min_q05=q_na(x$Target_joint_min,.05))
  })
}
summarize_balance <- function(d) split_apply(d,c("Scenario","Site","Arm","Covariate"),function(x) {
  data.frame(x[1,c("Scenario","Site","Arm","Covariate")],Nrep=nrow(x),
    Mean_abs_SMD_before=mean_na(abs(x$SMD_before)),Mean_abs_SMD_after=mean_na(abs(x$SMD_after)),
    Mean_abs_SMD_oracle=mean_na(abs(x$SMD_oracle)),
    Fraction_abs_SMD_before_gt_01=mean_na(abs(x$SMD_before)>.1),
    Fraction_abs_SMD_after_gt_01=mean_na(abs(x$SMD_after)>.1))
})
summarize_strata <- function(d) split_apply(d,c("Scenario","Site","Arm","Stratum"),function(x) {
  data.frame(x[1,c("Scenario","Site","Arm","Stratum")],Mean_n_target=mean(x$N_target),
    Mean_n_arm=mean(x$N_arm),Mean_target_share=mean(x$Target_share),Mean_arm_share=mean(x$Arm_share),
    Fraction_empty_source_cell=mean(x$Empty_source_cell))
})

# Relate coverage to overlap across replicates. This is exploratory association,
# not proof that poor overlap causes undercoverage. Worst-arm ESS quartiles are
# defined separately for each scenario and source, using the observed ESS.
coverage_by_overlap <- function(raw,overlap) {
  d <- raw[raw$Causal_estimand_in_article & grepl("^psi_0,",raw$Estimand),]
  if (!nrow(d)) return(NULL)
  d$Site <- as.integer(sub("psi_0,","",d$Estimand,fixed=TRUE))
  ov <- split_apply(overlap,c("Scenario","rep","Site"),function(x) data.frame(
    x[1,c("Scenario","rep","Site")],Worst_arm_ESS=min(x$ESS),Worst_arm_ESS_fraction=min(x$ESS_fraction),
    Worst_joint_q01=min(x$Target_joint_q01),Max_weight=max(x$Source_h_max),
    Worst_abs_SMD=max(x$Max_abs_SMD_after),Worst_Q_RMSE=max(x$Q_RMSE_target)))
  d <- merge(d,ov,by=c("Scenario","rep","Site"),all.x=TRUE,sort=FALSE)
  stopifnot(all(is.finite(d$Worst_arm_ESS)))
  d$ESS_group <- NA_integer_
  for (ids in split(seq_len(nrow(d)),d[c("Scenario","Site","Method")],drop=TRUE)) {
    # Rank-based groups remain well defined even when quantile cutpoints tie.
    d$ESS_group[ids] <- pmin(4L,ceiling(4*rank(d$Worst_arm_ESS[ids],ties.method="first")/length(ids)))
  }
  split_apply(d,c("Scenario","Site","Method","ESS_group"),function(x) {
    error <- x$Estimate-x$Truth; se <- sqrt(x$Vhat); covered <- abs(error)<=qnorm(.975)*se
    data.frame(x[1,c("Scenario","Site","Method","ESS_group")],Nrep=nrow(x),
      Mean_worst_arm_ESS=mean(x$Worst_arm_ESS),Mean_worst_joint_q01=mean(x$Worst_joint_q01),
      Mean_max_weight=mean(x$Max_weight),Mean_max_abs_SMD=mean(x$Worst_abs_SMD),
      Mean_max_Q_RMSE=mean(x$Worst_Q_RMSE),Bias=mean(error),Empirical_variance=var(x$Estimate),
      Mean_Vhat=mean(x$Vhat),Coverage=mean(covered),MCSE_coverage=sqrt(mean(covered)*(1-mean(covered))/nrow(x)))
  })
}

# 11. Checkpoints, resume and validation --------------------------------------
# Each chunk is atomically saved only after all of its replicates complete.
# A failed or interrupted chunk is rerun with identical per-replicate seeds.
# A manifest prevents mixing results across settings or software versions.
# B, worker count and chunk size may change on resume; all statistical settings
# are fixed. Use a new SIM_OUTPUT directory when changing the analysis code.
atomic_rds <- function(x,path) {
  tmp <- tempfile("checkpoint_",tmpdir=dirname(path)); on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp,compress=TRUE)
  if (!file.rename(tmp,path)) stop("Cannot save checkpoint: ",path)
}
combine_chunks <- function(chunks) {
  if (!length(chunks)) return(NULL)
  nm <- c("raw","overlap","balance","strata","covariance")
  setNames(lapply(nm,function(key) do.call(rbind,lapply(chunks,`[[`,key))),nm)
}
script_version <- "article-grf-overlap-1.0.0"
config <- list(version=script_version,n=n,K=K,nfolds=nfolds,num.trees=num.trees,clip=clip,
  base_seed=base_seed,oracle=ORACLE_DIAGNOSTICS,R_version=as.character(getRversion()),RNG=RNGkind(),
  packages=sapply(c("grf","nnet","future.apply","future","parallelly"),function(p) as.character(packageVersion(p))))
run_simulation <- function(scenario) {
  path <- file.path(output_dir,paste0(scenario,"_n",n,"_trees",num.trees,"_folds",nfolds,"_seed",base_seed))
  dir.create(path,recursive=TRUE,showWarnings=FALSE); manifest <- file.path(path,"manifest.rds")
  expected <- c(config,list(scenario=scenario,truth=Truth[[scenario]]))
  batch_files <- function() list.files(path,"^batch_[0-9]+_[0-9]+\\.rds$",full.names=TRUE)
  if (file.exists(manifest)) {
    if (!identical(readRDS(manifest),expected)) stop("Incompatible checkpoint manifest: ",path)
  } else {
    if (length(batch_files())) stop("Existing batches without a manifest: ",path)
    atomic_rds(expected,manifest)
  }
  load_chunks <- function() lapply(batch_files(),readRDS)
  chunks <- load_chunks(); old <- combine_chunks(chunks)
  done <- if (is.null(old)) integer() else unique(old$raw$rep)
  expected_rows <- (if (endsWith(scenario,"_one")) 2L else 2L*(K+2L))*(if (ORACLE_DIAGNOSTICS) 2L else 1L)
  if (!is.null(old)) stopifnot(!anyDuplicated(old$raw[c("rep","Method","Estimand","Weighting")]),
    all(table(old$raw$rep)==expected_rows))
  todo <- setdiff(seq_len(B),done)
  cat(sprintf("%s: %d/%d replications already completed\n",scenario,sum(done<=B),B))
  if (length(todo)) for (ids in split(todo,ceiling(seq_along(todo)/chunk_size))) {
    res <- future.apply::future_lapply(ids,one_rep,scenario=scenario,future.seed=TRUE,future.scheduling=1)
    batch <- combine_chunks(res)
    stopifnot(nrow(batch$raw)==expected_rows*length(ids),all(is.finite(batch$raw$Estimate)),
      all(is.finite(batch$raw$Vhat)),all(batch$raw$Vhat>=0))
    atomic_rds(batch,file.path(path,sprintf("batch_%06d_%06d.rds",min(ids),max(ids))))
    done <- union(done,ids)
    cat(sprintf("%s: %d/%d replications saved\n",scenario,sum(done<=B),B)); flush.console()
  }
  ans <- combine_chunks(load_chunks())
  ans <- lapply(ans,function(d) if (is.null(d)) NULL else d[d$rep<=B,,drop=FALSE])
  stopifnot(nrow(ans$raw)==expected_rows*B,!anyDuplicated(ans$raw[c("rep","Method","Estimand","Weighting")]),
    setequal(ans$raw$rep,seq_len(B)),all(is.finite(ans$raw$Estimate)),all(is.finite(ans$raw$Vhat)))
  expected_overlap <- if (endsWith(scenario,"_one")) 2L else 2L*K
  stopifnot(nrow(ans$overlap)==expected_overlap*B,nrow(ans$balance)==expected_overlap*5L*B,
    nrow(ans$strata)==expected_overlap*20L*B)
  for (key in names(ans)) if (!is.null(ans[[key]])) write.csv(ans[[key]],file.path(path,paste0(key,".csv")),row.names=FALSE)
  write.csv(summarize_simulation(ans$raw),file.path(path,"summary_all.csv"),row.names=FALSE)
  ans
}

# 12. Publication-ready exports and diagnostic figures ------------------------
# Bias in the manuscript is absolute bias (abs(mean estimate - truth)); signed
# bias is retained separately. S2 one-stage is excluded from causal summaries.
# CSV exports retain full precision; formatting is deferred to the LaTeX table.
write_csv <- function(x,name) if (!is.null(x)) write.csv(x,file.path(output_dir,name),row.names=FALSE)
plot_diagnostics <- function(overlap,performance) {
  d <- overlap; if (!nrow(d)) return(invisible(NULL))
  for (scenario in unique(d$Scenario)) {
    x <- d[d$Scenario==scenario,]; pooled <- all(x$Site==0L)
    if (pooled) {
      labels <- factor(paste0("Pooled/A",x$Arm),levels=paste0("Pooled/A",0:1))
    } else {
      labels <- paste0("S",x$Site,"/A",x$Arm)
      labels <- factor(labels,levels=as.vector(t(outer(paste0("S",1:K),paste0("/A",0:1),paste0))))
    }
    grDevices::png(file.path(output_dir,paste0(scenario,"_overlap_diagnostics.png")),width=1800,height=1300,res=170)
    tryCatch({
      par(mfrow=c(2,2),mar=c(5,4,3,1))
      boxplot(x$ESS_fraction~labels,las=2,main="Effective sample size / observed arm size",ylab="ESS fraction",outline=FALSE)
      boxplot(x$Target_joint_q01~labels,las=2,log="y",main="Target joint probability: 1st percentile",ylab=if (pooled) "P(S>0,A=a | L)" else "P(S=k,A=a | L)",outline=FALSE)
      boxplot(x$Source_h_max~labels,las=2,log="y",main="Maximum observed transport weight",ylab="Weight",outline=FALSE)
      boxplot(x$Max_abs_SMD_after~labels,las=2,main="Maximum weighted covariate imbalance",ylab="Absolute SMD",outline=FALSE)
      abline(h=.1,lty=2,col="grey40")
    },finally=grDevices::dev.off())
    p <- performance[performance$Scenario==scenario & grepl("^psi_0,",performance$Estimand),]
    if (!nrow(p)) next
    p$Site <- as.integer(sub("psi_0,","",p$Estimand,fixed=TRUE))
    grDevices::png(file.path(output_dir,paste0(scenario,"_coverage_variance.png")),width=1500,height=800,res=150)
    tryCatch({
      par(mfrow=c(1,2),mar=c(4,4,3,1))
      mm <- unique(p$Method); cols <- seq_along(mm)
      for (metric in c("Coverage","Vhat_over_EmpVar")) {
        y <- p[[metric]]; ylim <- if (metric=="Coverage") c(min(.8,y,na.rm=TRUE),1) else range(c(1,y),finite=TRUE)
        plot(1:K,rep(NA_real_,K),ylim=ylim,xlab="Source population",ylab=metric,xaxt="n",main=metric)
        axis(1,at=1:K); abline(h=if (metric=="Coverage") .95 else 1,lty=2)
        for (i in seq_along(mm)) {
          a <- p[p$Method==mm[i],]; a <- a[order(a$Site),]
          lines(a$Site,a[[metric]],type="b",pch=i,col=cols[i])
        }
        legend("bottomleft",legend=mm,col=cols,pch=seq_along(mm),lty=1,bty="n",cex=.75)
      }
    },finally=grDevices::dev.off())
  }
  invisible(NULL)
}
main <- function() {
  stopifnot(B>=2L,n>=100L,num.trees>=10L,length(RUN_SCENARIOS)>0L,!anyDuplicated(RUN_SCENARIOS),all(RUN_SCENARIOS %in% names(Truth)))
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
  config_path <- file.path(output_dir,"run_configuration.rds")
  if (!file.exists(config_path)) atomic_rds(config,config_path) else
    if (!identical(readRDS(config_path),config)) stop("Output configuration differs; choose another SIM_OUTPUT directory.")
  truth_table <- do.call(rbind,lapply(c("S1_one","S2_one"),function(s) {
    t <- Truth[[s]]; data.frame(Scenario=substr(s,1,2),Estimand=c(paste0("psi_0,",1:K),"one-stage functional","uniform aggregate","sample-size aggregate"),
      Truth=c(t$psi_site,t$one_stage,t$uniform_reference,t$weighted_reference),
      Tau2=c(rep(NA_real_,K+1),t$tau2_uniform,t$tau2_weighted),
      Causal_estimand_in_article=c(rep(TRUE,K),s!="S2_one",TRUE,TRUE))
  }))
  write_csv(truth_table,"true_values.csv")
  write_csv(population_overlap(),"population_overlap_exact.csv")
  print(truth_table,row.names=FALSE,digits=8)
  future::plan(future::multisession,workers=workers); on.exit(future::plan(future::sequential),add=TRUE)
  results <- lapply(RUN_SCENARIOS,run_simulation); names(results) <- RUN_SCENARIOS
  all <- combine_chunks(results); perf <- summarize_simulation(all$raw)
  grf_only <- grepl("-GRF$",perf$Method)
  manuscript <- perf[grf_only & perf$Causal_estimand_in_article & perf$Weighting!="sample_size",]
  manuscript <- manuscript[order(substr(manuscript$Scenario,1,2),
    match(manuscript$Estimand,c("one-stage",paste0("psi_0,",1:K),"aggregate")),
    match(manuscript$Method,c("OS-GRF","TMLE-GRF"))),]
  manuscript <- manuscript[,c("Scenario","Estimand","Method","Weighting","Nrep","Mean_truth","Mean_estimate",
    "Absolute_bias","Signed_bias","Empirical_variance","Mean_Vhat","Coverage","Mean_tau2","Mean_I2")]
  descriptive <- perf[grf_only & perf$Scenario=="S2_one",c("Method","Nrep","Mean_estimate","Empirical_variance","Mean_Vhat")]
  write_csv(manuscript,"article_main_table.csv")
  write_csv(descriptive,"article_S2_one_stage_descriptive.csv")
  write_csv(perf,"all_performance_including_oracle_and_statistical_functional.csv")
  write_csv(perf[grf_only & perf$Weighting=="sample_size",],"legacy_sample_size_weighted_aggregate.csv")
  write_csv(summarize_overlap(all$overlap),"positivity_by_site_and_arm.csv")
  write_csv(summarize_balance(all$balance),"covariate_balance_by_site_and_arm.csv")
  write_csv(summarize_strata(all$strata),"local_support_by_covariate_stratum.csv")
  write_csv(coverage_by_overlap(all$raw,all$overlap),"coverage_by_ESS_quartile.csv")
  # This compact source-level file is useful for manuscript discussions of S4/S5.
  write_csv(perf[perf$Causal_estimand_in_article & grepl("^psi_0,",perf$Estimand),],"site_coverage_and_influence_diagnostics.csv")
  plot_diagnostics(all$overlap,perf)
  print(manuscript,row.names=FALSE,digits=5); print(descriptive,row.names=FALSE,digits=5)
  cat("\nAll simulation and diagnostic exports are in: ",normalizePath(output_dir),"\n",sep="")
  invisible(results)
}

# 13. Entry point ------------------------------------------------------------
# Set SIM_DEFINE_ONLY=1 to load functions and check exact truths without running.
if (Sys.getenv("SIM_DEFINE_ONLY","0")!="1") main()
