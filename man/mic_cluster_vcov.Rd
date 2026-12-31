\name{mic_cluster_vcov}
\alias{mic_cluster_vcov}
\title{Cluster-robust covariance of a fitted MIC regression}
\description{Sandwich covariance of the fitted coefficients and log scale,
with whole clusters as the independent units.}
\section{When to use}{
You need the cluster-robust variance itself, for a contrast of your own.
}
\usage{
mic_cluster_vcov(model, cluster = NULL, type = c("CR1", "CR2"))
}
\arguments{
\item{model}{An object returned by \code{\link{fit_micsurv}} with family
loglogistic, lognormal or weibull.}
\item{cluster}{Optional cluster ID per analysis row. Default uses the cluster
column recorded at fitting.}
\item{type}{\code{"CR1"} scales the meat by \code{G/(G-1)}, the same factor for
every cluster. \code{"CR2"} instead adjusts each cluster's score sum for the
shrinkage the fitting applies to it, which depends on how much of the
information that cluster carries.}
}
\details{
The log likelihood of one reading is \code{log(F(zu)-F(zl))} for standardized
interval endpoints \code{zl} and \code{zu}, so its scores are
\code{(f(zl)-f(zu))/((F(zu)-F(zl))*sigma)} for the linear predictor and
\code{(zl*f(zl)-zu*f(zu))/(F(zu)-F(zl))} for the log scale. An infinite
endpoint contributes nothing to either: in each supported family the density
decays faster than its argument grows. Left, right and interval censoring are
all ordinary cases of the same expression, so no reading is dropped or treated
as exact.

The meat is the crossproduct of the frequency-weighted score sums of the
clusters, multiplied by \code{G/(G-1)}, and the bread is the model covariance.
Intervals built from this matrix should use \code{t(G-1)} quantiles rather than
normal ones; \code{\link{cluster_contrast}} does so with
\code{uncertainty="cluster_sandwich"}. The returned matrix carries the cluster
count and degrees of freedom as attributes.

The CR1 sandwich is consistent as the number of clusters grows. With few
clusters it is downward biased, and no factor of the \code{G/(G-1)} form removes
the part of that bias which comes from the design: the cluster whose readings
carry most of the information about a contrast has its own score sum shrunk
hardest by the fitting, and the shrinkage differs between clusters.

\code{type="CR2"} removes that part. Writing \code{I_g} for the observed
information of cluster \code{g} and \code{A} for the sum over clusters, each
score sum is premultiplied by
\code{I_g^(1/2) (I - I_g^(1/2) A^(-1) I_g^(1/2))^(-1/2) I_g^(-1/2)}, which makes
the adjusted crossproduct unbiased for \code{I_g} when the working model
\code{Var(s_g) = I_g} holds. This is the cluster-level analogue of the
Bell-McCaffrey adjustment for least squares. The observed information of a
single cluster need not be positive definite: a cluster far from the fitted
curve has directions with negative eigenvalues. The adjustment is made in the
directions with positive eigenvalues, and in the others the score sum enters as
it is. The information blocks come from
analytic second derivatives of the interval log likelihood, so their sum equals
the model's own observed information, which the tests check against
\code{solve(vcov(model))}.

With few clusters the standard error is not the only problem: the variance
estimate itself behaves like a scaled chi-square on fewer than \code{G-1}
degrees of freedom, and \code{cluster_contrast(uncertainty="cluster_cr2")}
reports the Satterthwaite approximation for each contrast beside its interval.
Because those degrees of freedom depend on the contrast, the matrix returned
here carries none.
}
\value{A covariance matrix over the coefficients and \code{Log(scale)}. The CR1
matrix carries attributes \code{n_clusters} and \code{df}; the CR2 matrix
carries \code{n_clusters} only, because its degrees of freedom are
contrast-specific.}
\examples{
d <- data.frame(arm = rep(c("early", "late"), each = 24),
  lab = rep(paste0("L", 1:8), each = 6),
  mic = c("<=1", "<=1", "2", "2", "4", "4",    "<=1", "2", "2", "2", "4", ">4",
          "2", "2", "4", "4", ">4", ">4",      "<=1", "<=1", "<=1", "2", "2", "4",
          "2", "4", "4", ">4", ">4", ">4",     "2", "2", "2", "4", "4", ">4",
          "<=1", "2", "4", "4", "4", ">4",     "2", "4", "4", ">4", ">4", ">4"))
fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d, cluster = lab)
# The laboratories differ, so there is variation between them to measure.
sandwich <- mic_cluster_vcov(fit)
round(sandwich, 4)
cr2 <- mic_cluster_vcov(fit, type = "CR2")
round(cr2, 4)
}
\seealso{\code{\link{cluster_contrast}}}
