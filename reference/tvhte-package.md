# tvhte: Time-Varying Heterogeneous Treatment Effects in Event Studies

Suppose the outcome is persistent and the effect in a given year varies
across people. I use the two-step semiparametric estimator of Botosaru
and Liu (2025). We keep the number of parameters down by fitting an
autoregression to the event-time effects. First we use a Gaussian
working distribution for the random coefficients and estimate the common
parameters by quasi-maximum likelihood. We then use empirical Bayes with
Tweedie’s formula or Gaussian conjugacy to estimate the path for each
person. With the homogeneous feedback option of Botosaru and Liu (2026)
we can separate the direct effect from the adjustment through the
covariates.

## See also

Useful links:

- <https://xiangao.github.io/tvhte/>

- <https://github.com/xiangao/tvhte>

- Report bugs at <https://github.com/xiangao/tvhte/issues>

## Author

**Maintainer**: Xiang Ao <xiangao@gmail.com>

Authors:

- Xiang Ao <xiangao@gmail.com>
