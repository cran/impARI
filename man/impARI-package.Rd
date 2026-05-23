\name{impARI-package}
\alias{impARI-package}
\alias{impARI}
\docType{package}
\title{
  Improving Permutation-Based All-Resolutions Inference ('impARI')
}
\description{
The goal is to improve a permutation-based approach (R package: 'pARI') for simultaneous inference on the true discovery proportion by a branch-and-bound algorithm. It is designed to return a list with a bracketing for the true discovery proportion, rather than a single lower bound from 'pARI'. For more details see Andreella. A, et.al (2023) <doi:10.1002/sim.9725>.
}
\details{
The main function in the package is impARI:

impARI(pmat, set, maxit, family, delta, alpha)}

\arguments{
\item{pmat}{P-value matrix where columns represent the \eqn{m} variables and rows the \eqn{w} permutations.}

\item{set}{Integer vector which expresses the index set of features of interest.}

\item{maxit}{Integer to specify the maximum number of iterations for branch and bound.}

\item{family}{String character. Name of the family confidence envelope to compute the critical vector 
from \code{"simes"}, \code{"aorc"}, \code{"beta"}, \code{"higher.criticism"}, and \code{"power"}. "simes" is with fast computational tricks.}

\item{delta}{Non-negative integer \eqn{\delta} value. }

\item{alpha}{Significance level between 0 and 1.}

\item{goleft}{Boolean variable to decide which direction to go in branch and bound algorihtm, the default is go left first, i.e. the subspace to force a feature in.}
}
\value{
by default returns a list with the following objects: 
 \item{TD}{lower bound for the number of true discoveries in the set selected}
 \item{TD_heuristic}{heuristic lower bound for the number of true discoveries in the set selected}
 \item{TDP}{lower true discovery proportion of true discoveries in the set selected}
 \item{iter}{the number of iterations at the end point, either iter< maxit when the procedure is converged or iter = maxit}
 \item{Queue}{queue of non-calculated child spaces in branch and bound algorihtm.}
}

  

\author{
Ningning Xu, ningningxu312@gmail.com.

Maintainer: Ningning Xu <ningningxu312@gmail.com>
}
\references{
Andreella, A., Hemerik, J., Finos, L., Weeda, W., & Goeman, J. (2023). Permutation-based true discovery proportions for functional magnetic resonance imaging cluster analysis. Statistics in Medicine.

Rosenblatt, J. D., Finos, L., W., W. D., Solari, A., and Goeman, J. J. (2018). All-resolutions inference for brain imaging. NeuroImage, 181:786-796.

Hemerik, J., Solari, A., and Goeman, J. J. (2019). Permutation-based simultaneous confidence bounds for the false discovery proportion. Biometrika, 106(3):635-649.
}
\keyword{ impARI }
%\seealso{
%  Optional links to other man pages
%}
\examples{
  #### example
# simulated data ----------------------------------------------------------
m = 10  # features
B = 100 # permutations
set.seed(123)
# create a p-value matrix with m features as columns and B permutations as rows
pmat <- matrix(runif(m * B), nrow = B, ncol = m)
# print(p_value_matrix)

## set of interest
set_interest =  1:m

res = impARI(pmat = pmat, set = set_interest, maxit = 10, family = "simes", delta = 0, alpha=0.05)
res
}
