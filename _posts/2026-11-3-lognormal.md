---
title: The Log-normal Distribution
author: Tarik Benaddi
category: Statistics
layout: post
published: true
---

## Introduction

The Normal distribution is often presented as a universal approximation for a wide range of phenomena, from the heights of a country's population to the weight of apples in a bag, and even income distributions or asset prices. In wireless communications, it is the first approximation for many noise sources.

<figure>
  <img src="/assets/posts/lognormal/normal_pdf.png" alt="Normal PDFs for several values of the mean and variance, with the negative part of one curve shaded" width="700"/>
  <figcaption>The Normal PDF for a few parameter values. However small, the shaded area below zero is never exactly zero.</figcaption>
</figure>

However, a closer look reveals a fundamental inconsistency: the support of a Normal random variable is the whole real line, from $$-\infty$$ to $$+\infty$$. Sure, the probability of a negative value becomes tiny when the mean is large compared with the standard deviation, but quantities such as heights or stock prices can never be negative.

<!-- excerpt_separator -->

In statistics, there is a less popular but equally useful distribution that addresses this issue: the Log-normal distribution. Unlike the Normal, it only takes positive values, which makes it a better first approximation for data where negative values are physically impossible.

Back to wireless communications. Additive Gaussian noise is widely used because of its simplicity and mathematical tractability: the mean and variance are independent parameters, the density is symmetric, the Gaussian integral is known in closed form, and the family is stable under convolution, product of densities and Fourier transform. Yet it does not always match observations. Its use is usually justified by the Central Limit Theorem (CLT)[^1], which states that the sum of many independent, identically distributed (i.i.d.) random variables with finite variance tends to follow a Normal distribution.

However, the additive assumption does not hold in every system. In some cases the noise is multiplicative rather than additive. Take free-space optical communications as an example. Atmospheric turbulence causes scintillation, which acts multiplicatively on the signal intensity. The received power $$q(t)$$ is the product of the transmitted power $$p(t)$$ and a multiplicative noise term $$n(t)$$, which may itself be the product of several independent factors:

$$n(t) = n_1(t) \times n_2(t) \times \dots$$

We would like a counterpart of the CLT for the product of many random variables instead of their sum. A general theorem of that kind is not straightforward, and the literature only covers specific cases. The trick is to take logarithms: the product becomes a sum, the usual CLT applies, and the Log-normal distribution comes out.

## Construction

Consider the signal model $$q = Y \cdot p$$, where the random variable $$Y = \prod_{i=1}^n Y_i$$ and the $$Y_i$$ are i.i.d. strictly positive random variables (time dependency is omitted for notational simplicity).

The key idea is to turn the multiplicative noise model into an additive one by moving to the logarithmic domain. Taking the natural logarithm of both sides gives

$$\ln(q) = \ln(p) + \sum_{i=1}^n \ln(Y_i)$$

This only works for strictly positive quantities, such as signal power levels or stock prices. We obtain a new signal model in which the signal of interest, $$\ln(p)$$, is corrupted by the additive noise $$Z_n \triangleq \sum_{i=1}^n \ln(Y_i)$$.

Since the $$\ln(Y_i)$$ are i.i.d., the classical CLT applies again, provided $$\ln(Y_i)$$ has a finite variance: for large $$n$$, $$Z_n$$ is approximately Normal, $$Z_n \approx \mathcal{N}(\mu, \sigma^2)$$, with $$\mu = n\,E[\ln Y_1]$$ and $$\sigma^2 = n\,\text{Var}(\ln Y_1)$$. Both parameters grow with $$n$$, so this is an approximation for large $$n$$, not a limit with fixed parameters. Consequently, $$Y = e^{Z_n}$$ is approximately Log-normally distributed.

<figure>
  <img src="/assets/posts/lognormal/product_clt.png" alt="Histograms of the sum of logs and of the product of 10 uniform random variables, with the Normal and Log-normal densities on top" width="768"/>
  <figcaption>200,000 draws of a product of 10 i.i.d. factors, each uniform on [0.5, 1.5]. Left: the sum of the logs is already close to Normal. Right: the product itself follows the Log-normal density with the same μ and σ².</figcaption>
</figure>

With a slight abuse of notation, we write $$\log\mathcal{N}(\mu, \sigma^2) \triangleq e^{\mathcal{N}(\mu, \sigma^2)}$$. The name is misleading: a Log-normal variable is the exponential of a Normal variable, not its logarithm. "Log-normal" should be read as "Normal in the log domain".

## Probability density function

Let $$Y \sim \mathcal{N}(\mu, \sigma^2)$$. We seek the probability density function (PDF) of $$X = e^Y$$. The PDF of $$Y$$ is

$$f_Y(y) = \frac{1}{\sigma\sqrt{2\pi}} \exp\left(-\frac{(y - \mu)^2}{2\sigma^2}\right)$$

Consider the transformation $$h: x \mapsto e^x$$ and its inverse $$h^{-1}: x \mapsto \ln(x)$$, so that

$$X = h(Y) = e^Y \quad \text{and} \quad Y = h^{-1}(X) = \ln(X)$$

Since $$h$$ is continuous and strictly monotone, the transformation theorem[^2] yields

$$f_X(x) = f_Y(h^{-1}(x)) \cdot \left|\frac{dh^{-1}(x)}{dx}\right| = f_Y(\ln x) \cdot \frac{1}{x}, \quad x > 0$$

and therefore

$$f_X(x) = \frac{1}{x\sigma\sqrt{2\pi}} \exp\left(-\frac{(\ln(x) - \mu)^2}{2\sigma^2}\right), \quad x > 0$$

Some observations:

1. It has the same form as the Normal PDF, with $$x$$ replaced by $$\ln(x)$$ and the whole expression divided by $$x$$.
2. Unlike the Normal PDF, it is not symmetric. The exponential stretches large values much more than small ones, which creates a long right tail.
3. The support of a Log-normal distribution is $$(0,+\infty)$$. Hence a shifted variable $$c+X$$, with $$c \neq 0$$, cannot be Log-normal, since its support is $$(c,+\infty)$$.

<figure>
  <img src="/assets/posts/lognormal/lognormal_pdf.png" alt="Log-normal PDFs for mu equal to 0 and sigma equal to 0.25, 0.5 and 1" width="700"/>
  <figcaption>The Log-normal PDF for μ = 0. The larger σ, the more skewed the density and the longer its right tail.</figcaption>
</figure>

## Cumulative distribution function

The cumulative distribution function (CDF) of the Normal distribution is

$$F_Y(y) = \int_{-\infty}^y f_Y(t) \, dt = \frac{1}{2} \left[1 + \text{erf}\left(\frac{y - \mu}{\sqrt{2}\sigma}\right)\right]$$

where $$\text{erf}(x) = \frac{2}{\sqrt{\pi}} \int_0^x e^{-t^2} \, dt$$.

For the Log-normal distribution, we integrate the PDF and substitute $$y = \ln(t)$$, so that $$dy = \frac{1}{t}\,dt$$:

$$F_X(x) = \int_0^x \frac{1}{t\sigma\sqrt{2\pi}} \exp\left(-\frac{(\ln(t) - \mu)^2}{2\sigma^2}\right) dt = \int_{-\infty}^{\ln(x)} \frac{1}{\sigma\sqrt{2\pi}} \exp\left(-\frac{(y - \mu)^2}{2\sigma^2}\right) dy$$

This integral has the same form as the Normal CDF, with upper limit $$\ln(x)$$ instead of $$x$$. Therefore

$$F_X(x) = \frac{1}{2} \left[1 + \text{erf}\left(\frac{\ln(x) - \mu}{\sqrt{2}\sigma}\right)\right]$$

At first glance this looks suspicious, as if we had simply substituted $$\ln(x)$$ for $$x$$ in the Normal CDF. But it follows directly from $$P(X \leq x) = P(Y \leq \ln(x))$$, which gives a shorter derivation that never touches the PDF.

<figure>
  <img src="/assets/posts/lognormal/lognormal_cdf.png" alt="Log-normal CDFs for mu equal to 0 and sigma equal to 0.25, 0.5 and 1, all crossing at x equal to 1" width="700"/>
  <figcaption>The Log-normal CDF for μ = 0. Whatever σ, half of the probability mass lies below the median e<sup>μ</sup>.</figcaption>
</figure>

## Some moments

Note that $$\mu$$ and $$\sigma^2$$ are the mean and variance of the underlying Normal variable $$Y$$, not of $$X$$. All the moments of $$X$$ follow from the moment generating function of $$Y$$ (see the section on the moment generating function below), using $$E[X^k] = E[e^{kY}]$$. In particular:

- **Expectation.** $$E[Y] = \mu$$, and $$E[X] = \int_0^\infty x f_X(x) \, dx = \exp\left(\mu + \frac{1}{2}\sigma^2\right)$$.

- **Variance.** $$\text{Var}(Y) = \sigma^2$$, and
$$\text{Var}(X) = E[(X - E[X])^2] = e^{2\mu+\sigma^2}\left(e^{\sigma^2} - 1\right) = e^{2\mu}\left(e^{2\sigma^2} - e^{\sigma^2}\right)$$

- **Median.** $$\text{med}(Y) = \mu$$, and $$\text{med}(X) = e^\mu$$.

- **Mode.** $$\text{mode}(Y) = \mu$$, and $$\text{mode}(X) = e^{\mu - \sigma^2}$$.

The mean and variance of $$X$$ depend on both $$\mu$$ and $$\sigma^2$$. Also, unlike the Normal distribution, where the mean, median and mode coincide, the Log-normal distribution is asymmetric: it is skewed to the right, with a long tail extending toward large values. For any $$\sigma > 0$$, the three are always ordered as

$$\text{mode}(X) < \text{med}(X) < E[X]$$

<figure>
  <img src="/assets/posts/lognormal/lognormal_skew.png" alt="Log-normal PDF with the mode, median and mean marked by vertical lines" width="700"/>
  <figcaption>Mode e<sup>μ−σ²</sup>, median e<sup>μ</sup> and mean e<sup>μ+σ²/2</sup> for μ = 0 and σ = 0.6. The long right tail pulls the mean beyond the median.</figcaption>
</figure>

## Interpretation of $$e^\mu$$ and $$e^{\sigma^2}$$

We saw that $$\mu$$ is the median of $$Y \sim \mathcal{N}(\mu, \sigma^2)$$ and that $$e^\mu$$ is the median of $$X \sim \log\mathcal{N}(\mu,\sigma^2)$$. However, the variance of $$X$$ is not $$e^{\sigma^2}$$. What does this quantity represent, then? It has no simple direct interpretation, but it is clearly tied to the dispersion of the distribution. In fact, the Log-normal distribution has a natural connection to geometric measures because of its multiplicative nature:

- The geometric mean of $$X$$ is the exponential of the arithmetic mean of $$\ln X$$. For a sample $$x_1, \dots, x_N$$ with $$y_i = \ln x_i$$, it converges to $$e^\mu$$ as $$N$$ grows:

$$\text{GM}(X) = \left(\prod_{i=1}^N x_i\right)^{\frac{1}{N}} = \exp\left(\frac{1}{N}\sum_{i=1}^N y_i\right) \xrightarrow[N\to\infty]{} e^{\mu}$$

- Similarly, the geometric standard deviation is $$\text{GSD}(X) = e^{\sigma}$$, so the geometric variance is $$\text{GSD}(X)^2 = e^{\sigma^2}$$. This is a convention: the geometric variance is defined as the square of the geometric standard deviation.

The geometric mean is useful when the underlying process is multiplicative rather than additive. In finance, for example, it is used to compute average rates of return over time, since returns compound.

Another place where $$e^{\sigma^2}$$ shows up is the squared ratio between the arithmetic mean $$\text{AM}(X) = E[X]$$ and the geometric mean of $$X$$ (the AM-GM ratio):

$$\left(\frac{\text{AM}(X)}{\text{GM}(X)}\right)^2 = \left(\frac{\exp(\mu + \frac{\sigma^2}{2})}{\exp(\mu)}\right)^2 = e^{\sigma^2}$$

A closely related quantity is the coefficient of variation[^3] $$C$$:

$$C=\frac{\sqrt{\text{Var}(X)}}{E[X]}=\sqrt{e^{\sigma^2}-1}$$

Unlike the standard deviation, $$C$$ is dimensionless, which makes it convenient for comparing variability across data sets with different units or very different means. For a Log-normal variable, it depends only on $$\sigma$$. We will meet it again in the optical communications example below.

## Moment generating function

For the underlying Normal variable $$Y$$, the moment generating function (MGF) is defined for every real $$t$$:

$$M_Y(t) = E[e^{tY}] = \exp\left( \mu t + \frac{1}{2}\sigma^2 t^2\right), \quad t \in \mathbb{R}$$

Since $$X^t = e^{tY}$$, this gives all the moments of $$X$$, of any real order:

$$E[X^t] = \exp\left( \mu t + \frac{1}{2}\sigma^2 t^2\right), \quad t \in \mathbb{R}$$

Taking $$t = 1$$ and $$t = 2$$ recovers the mean and variance given above.

A subtle point is that this is not the MGF of $$X$$. The MGF of $$X$$ would be $$M_X(t) = E[e^{tX}]$$, and for the Log-normal distribution it diverges for every $$t > 0$$, because $$e^{tx}$$ grows faster than the density $$f_X(x)$$ decays. So the Log-normal distribution has finite moments of all orders, yet no MGF in any neighborhood of zero. A related consequence is that its moments do not uniquely determine the distribution: other distributions share exactly the same moments.

## Entropy

The differential entropy measures the average "surprise" of a sample drawn from a distribution. For a random variable $$X$$ with PDF $$f_X$$, it is defined as

$$h(X) = -E[\ln f_X(X)]$$

For a Log-normal distribution, the PDF is

$$f_X(x) = \frac{1}{x\sigma\sqrt{2\pi}} \exp\left(-\frac{(\ln x - \mu)^2}{2\sigma^2}\right)$$

Taking the logarithm:

$$\ln f_X(x) = -\frac{1}{2}\ln(2\pi\sigma^2) - \ln(x) - \frac{(\ln x - \mu)^2}{2\sigma^2}$$

Using $$\ln(X) \sim \mathcal{N}(\mu, \sigma^2)$$, so that $$E[\ln X] = \mu$$ and $$E[(\ln X - \mu)^2] = \sigma^2$$, we obtain

$$h(X) = E\left[\frac{1}{2}\ln(2\pi\sigma^2) + \ln(X) + \frac{(\ln X - \mu)^2}{2\sigma^2}\right] = \frac{1}{2}\ln(2\pi\sigma^2) + \mu + \frac{1}{2} = \frac{1}{2}\ln(2\pi e\sigma^2) + \mu$$

In other words, the entropy of the Log-normal distribution is the entropy of the underlying Normal distribution shifted by $$\mu$$: $$h(X) = h(Y) + \mu$$.

The dependence on $$\mu$$ has a simple explanation. For the Normal distribution, $$\mu$$ only translates the density without changing its shape, so the entropy is unaffected. For the Log-normal distribution, $$X = e^{\mu} X_0$$ with $$X_0 \sim \log\mathcal{N}(0,\sigma^2)$$, so $$\mu$$ rescales the distribution: a larger $$\mu$$ makes the PDF wider and flatter, and the "surprise" grows. Indeed, scaling a variable by a factor $$a > 0$$ adds $$\ln a$$ to its differential entropy, here $$\ln e^{\mu} = \mu$$.

So, while the entropy of the Normal distribution depends only on $$\sigma^2$$, the entropy of the Log-normal distribution depends on both parameters $$\mu$$ and $$\sigma^2$$ of the underlying Normal distribution. Note also that, unlike the entropy of a discrete variable, the differential entropy can be negative, as happens here for small $$\sigma$$ (or very negative $$\mu$$).

<figure>
  <img src="/assets/posts/lognormal/lognormal_entropy.png" alt="Top: Normal and Log-normal PDFs for mu equal to 0 and 1. Bottom: differential entropy versus sigma for the Normal and Log-normal distributions" width="768"/>
  <figcaption>Top left: for the Normal, μ translates the PDF. Top right: for the Log-normal, μ rescales it (σ = 0.5). Bottom: differential entropy versus σ. Changing μ shifts the Log-normal curve up by μ nats, while the Normal curve does not move.</figcaption>
</figure>

## Back to free-space optical communications

We can now close the loop with the example from the introduction. In the weak turbulence regime, the Rytov approximation models the log-amplitude $$\chi$$ of the received optical field as a Gaussian random variable[^4]. This is the multiplicative picture from the introduction: along its path, the beam crosses many small turbulent eddies, each of which perturbs the field by a random factor. Since the intensity is the squared amplitude, $$I = I_0\, e^{2\chi}$$, and the received intensity is Log-normal.

It is customary to normalize the intensity so that $$E[I] = 1$$, the mean received power being handled by the link budget. With $$\ln I \sim \mathcal{N}(\mu, \sigma^2)$$, the condition $$E[I] = e^{\mu + \sigma^2/2} = 1$$ forces $$\mu = -\sigma^2/2$$. The strength of the fluctuations is measured by the scintillation index

$$\sigma_I^2 = \frac{\text{Var}(I)}{E[I]^2} = e^{\sigma^2} - 1$$

which is nothing but the squared coefficient of variation $$C^2$$ from the previous sections. Conversely, $$\sigma^2 = \ln(1 + \sigma_I^2)$$, so a single measured number, $$\sigma_I^2$$, fully specifies the channel.

The CDF then gives the fade probability, that is, the probability that the intensity drops below a threshold $$I_{\text{th}}$$:

$$P(I < I_{\text{th}}) = \frac{1}{2} \left[1 + \text{erf}\left(\frac{\ln(I_{\text{th}}) + \sigma^2/2}{\sqrt{2}\,\sigma}\right)\right]$$

For example, with $$\sigma_I^2 = 0.2$$ we get $$\sigma^2 = \ln(1.2) \approx 0.18$$. For a 3 dB fade, $$I_{\text{th}} = 0.5$$, and the formula gives $$P(I < 0.5) \approx 0.079$$: the received power is more than 3 dB below its mean about 8% of the time. This is the kind of number that drives the design of fade margins, interleavers and error correcting codes for optical links.

<figure>
  <img src="/assets/posts/lognormal/fso_intensity.png" alt="Log-normal PDFs of the normalized received intensity for three scintillation indices, with the area below 0.5 shaded for one of them" width="700"/>
  <figcaption>PDF of the normalized received intensity for three scintillation indices. The shaded area is the probability of a fade deeper than 3 dB when σ<sub>I</sub>² = 0.2.</figcaption>
</figure>

The Log-normal model is only valid for weak turbulence, that is, for small scintillation indices. In moderate to strong turbulence, it no longer matches measurements, and other models, such as the Gamma-Gamma distribution[^5], are used instead.

## Summary

- When a positive quantity results from many small, independent multiplicative effects, its logarithm is approximately Normal, and the quantity itself is approximately Log-normal.
- Everything about $$X = e^Y$$ follows from the Normal variable $$Y$$: the CDF, the moments $$E[X^t]$$, the median $$e^\mu$$ and the entropy $$h(Y) + \mu$$.
- The parameters $$\mu$$ and $$\sigma^2$$ are the mean and variance of $$\ln X$$, not of $$X$$. They are best read geometrically: $$e^\mu$$ is the median and geometric mean of $$X$$, and $$e^\sigma$$ is its geometric standard deviation.
- The Log-normal distribution has finite moments of every order, yet no moment generating function, and its moments do not determine it uniquely.

[^1]: [https://en.wikipedia.org/wiki/Central_limit_theorem](https://en.wikipedia.org/wiki/Central_limit_theorem)
[^2]: [https://www.cl.cam.ac.uk/teaching/2002/Probability/prob11.pdf](https://www.cl.cam.ac.uk/teaching/2002/Probability/prob11.pdf)
[^3]: [https://en.wikipedia.org/wiki/Coefficient_of_variation](https://en.wikipedia.org/wiki/Coefficient_of_variation)
[^4]: L. C. Andrews and R. L. Phillips, *Laser Beam Propagation through Random Media*, 2nd ed., SPIE Press, 2005.
[^5]: M. A. Al-Habash, L. C. Andrews and R. L. Phillips, "Mathematical model for the irradiance probability density function of a laser beam propagating through turbulent media", *Optical Engineering*, vol. 40, no. 8, 2001.
