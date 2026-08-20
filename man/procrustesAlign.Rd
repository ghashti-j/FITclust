\name{procrustesAlign}
\alias{procrustesAlign}
\title{Procrustes Alignment of Spectral Embeddings}

\usage{
procrustesAlign(newEmbed, refEmbed)
}

\arguments{
\item{newEmbed}{A numeric matrix, the embedding to rotate.}

\item{refEmbed}{A numeric matrix of the same dimension, the reference
embedding.}
}

\value{
The rotated embedding, a numeric matrix of the same dimension as
\code{newEmbed}.
}

\description{
Rotates one spectral embedding to best match a reference embedding in
Frobenius norm, which stabilizes the eigenvector basis across a sequence of
related problems.
}

\examples{
refEmbed <- matrix(rnorm(30), ncol = 3)
newEmbed <- refEmbed \%*\% qr.Q(qr(matrix(rnorm(9), 3)))
aligned <- procrustesAlign(newEmbed, refEmbed)
dim(aligned)
}
