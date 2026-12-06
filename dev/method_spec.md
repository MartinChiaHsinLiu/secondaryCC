# secondaryCC: method specification

Source: Wei J, Carroll RJ, Müller UU, Van Keilegom I, Chatterjee N.
"Robust estimation for homoscedastic regression in the secondary analysis of
case-control data." J R Stat Soc B (2013) 75(1):185-206,
doi:10.1111/j.1467-9868.2012.01052.x, and its supplementary material.

Status (2026-12-04): checked against the journal PDF and the supplement.
Equation numbers follow the paper; page numbers are journal pages.

## 1. Model (p. 186-187)

- Case-control sample (Y_i, X_i, D_i), i = 1..n; n_1 cases, n_0 controls,
  n = n_0 + n_1; pi_d = pr(D = d) in the population.
- Secondary regression (1): Y = alpha + mu(X, beta) + eps, eps independent
  of X with mean 0, otherwise unspecified. v1: mu(x, beta) = x^T beta.
- Disease model (2): pr(D = 1 | Y, X) = H{theta_0 + m(Y, X, theta_1)},
  H logistic. v1: m(y, x, theta_1) = theta_y y + x^T theta_x.
- kappa = theta_0 + log(n_1 / n_0) - log(pi_1 / pi_0); (kappa, theta_1) from
  ordinary logistic regression of D on (Y, X) (Prentice and Pyke, 1979).
- R_i(beta) = Y_i - mu(X_i, beta); Omega = (kappa, theta_1, theta_0).

## 2. General version, known pi_1 (section 3)

- (6), p. 189: theta_0 solves
  pi_1 = pi_1 n_1^-1 sum_i D_i H{theta_0 + m_i} +
         pi_0 n_0^-1 sum_i (1 - D_i) H{theta_0 + m_i},  m_i = m(Y_i, X_i, theta_1_hat).
- K (p. 189): K(r, x) = [1 + exp(kappa + m{r + mu(x), x, theta_1})] /
                        [1 + exp(theta_0 + m{r + mu(x), x, theta_1})].
- Ktilde (p. 190): Ktilde{R_i, X_j, D_j} = sum_d (n pi_d / n_d) I(D_j = d) K(R_i, X_j).
- (8): alpha_hat = sum_i R_i [n^-1 sum_j Ktilde_ij]^-1 / sum_i [n^-1 sum_j Ktilde_ij]^-1.
- (7): L{R, X, alpha, beta} = mu_beta(X, beta){R - alpha}.
- (9): Q(beta) = n^-1/2 sum_i [ L{R_i, X_i, alpha_hat} -
        sum_j L{R_i, X_j, alpha_hat} Ktilde_ij / sum_j Ktilde_ij ].
  With linear mu: Q = n^-1/2 sum_i (R_i - alpha_hat)(X_i - Xbar_i),
  Xbar_i = sum_j w_ij X_j, w_ij = Ktilde_ij / sum_j Ktilde_ij.
- Start beta at least squares among the controls (p. 189, step (e)).

## 3. Rare-disease version (section 4.1, p. 193-194)

- K*(r, x) = 1 + exp(kappa + m{r + mu(x), x, theta_1})   (16); Omega* = (kappa, theta_1).
- alpha_hat* and Q* use only the controls in the j-sums:
  alpha_hat* = sum_i R_i [n_0^-1 sum_j (1 - D_j) K*_ij]^-1 / sum_i [...]^-1.
- Typo in the paper: the numerator of Q*_n,est on p. 194 has S*{...}; the
  supplement (S.4) shows it is K*, which we use.
- The paper's simulations (section 5) use this version with asymptotic SEs.
- Discussion (p. 198): biases arise as the disease probability increases.

## 4. Inference

- Bootstrap (section 3.7.1): resample controls and cases separately with
  replacement (n_0, n_1 fixed) and re-estimate everything.
- Asymptotic (Theorem 1, appendix B), with Q = sum_i q_i un-normalised:

      beta_hat - beta = -M_beta^-1 n^-1 sum_i Lambda_i
      Lambda_i = T_i - h2_i + M_Omega IF_i
      Var(beta_hat) = M_beta^-1 [n^-2 sum_d sum_{i in d} (Lambda_i - mean_d)
                      (Lambda_i - mean_d)^T] M_beta^-T

  - T_i: summand of Q at beta_hat, (R_i - alpha_hat)(X_i - Xbar_i).
  - M_beta, M_Omega: Jacobians of n^-1 Q in beta and in Omega (numerical).
  - IF_i: influence of Omega_hat. Logistic part I^-1 z_i (D_i - H_i), z_i =
    (1, Y_i, X_i), I = n^-1 sum H_i (1 - H_i) z_i z_i^T. theta_0 (general
    version, assumption 4): Psi_i = -{psi_i + g_1^T IF_theta1,i} / g_0 with
    g_0 = dg/dtheta_0, g_1 = dg/dtheta_1 for g the left minus right side of
    (6), psi_i = (n pi_{D_i} / n_{D_i}) {H(theta_0 + m_i) - group mean}.
  - h2_k: projection of the double sum in Q onto subject k (lemma 1):
        h2_k = sum_i w_ik L(R_i, X_k) - sum_i w_ik Lbar_i
             = sum_i w_ik (R_i - alpha_hat)(X_k - Xbar_i).
    Appendix B writes h2 through h_1j, which also carries projections on the
    residual argument. In a direct Hajek projection those vanish, because the
    kernel W is centred over the mixture of the j-sum
    (sum_d (n_d / n) E[W(r, Z) | D = d] = 0 for every r), leaving
    h2_k = sum_d (n_d / n) Q_2d(Z_k). We implement this form and validate it
    against the bootstrap and the Monte Carlo SD (dev/validation.md).
  - Theorem 1 covers beta only; the intercept SE comes from the bootstrap.

## 5. Simulation design (section 5, p. 195-196)

- X ~ U(0, 1); Y = X + eps (alpha = 0, beta = 1); logit pr(D = 1) =
  -5.5 + theta_y Y + X, theta_y in {0, 0.25, 0.5}; disease rates about
  0.007, 0.008, 0.010.
- eps: N(0, 1), or a centred and scaled gamma with shape 0.4 (Table 1
  footnote; the text says "scale parameter 0.4").
- n_1 = n_0 = 500 (Table 1) and 150 (Table 2); 1000 data sets.
- Methods: controls-only OLS, SPMLE (normality), Robust (rare-disease
  version, asymptotic SE), All (pooled OLS ignoring the design).
- Robust column of the paper (mean / sd / est. sd / 90% / 95% / MSE eff):

  | n per group | theta_y | normal | gamma |
  |---|---|---|---|
  | 500 | 0 | 1.001 / .119 / .121 / .918 / .965 / 1.537 | 1.003 / .120 / .121 / .899 / .944 / 1.665 |
  | 500 | 0.25 | 0.990 / .117 / .119 / .908 / .958 / 1.720 | 0.993 / .120 / .123 / .901 / .947 / 1.643 |
  | 500 | 0.5 | 0.989 / .117 / .120 / .904 / .948 / 1.704 | 1.024 / .147 / .149 / .905 / .957 / 0.938 |
  | 150 | 0 | 1.005 / .233 / .230 / .910 / .965 / 1.509 | 1.019 / .236 / .230 / .916 / .959 / 1.526 |
  | 150 | 0.25 | 0.983 / .220 / .227 / .933 / .968 / 1.856 | 0.974 / .223 / .232 / .928 / .968 / 1.551 |
  | 150 | 0.5 | 0.974 / .222 / .235 / .936 / .973 / 1.597 | 1.006 / .295 / .311 / .938 / .969 / 0.806 |
