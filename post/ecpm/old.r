Start by simulating results for the case where there is no $X$ effect, and $\mu_{0}=\mu{1}=0$, $\sigma_{0}=\sigma_{1}=1$, $n=50$ per group.  Use various amounts of binning of $Y$ for reasons that will be explained later.  Run 500 simulations per combination of $n$ (per group) and binning level, which is controlled by m, the minimum number of observations to have in a group.  Each group is represented by the mean of the original $Y$-values in the group.

```{r}
ns <- c(seq(20, 200, by=5), seq(210, 500, by=10), seq(550, 1000, by=50))
d <- setDT(expand.grid(m=c(1, 5, 10),
                       n=ns,
                       reps=1:500))
d <- d[n > 2 * m, ]
set.seed(11)
if(file.exists('sim1.rds')) r <- readRDS('sim1.rds') else {
  r <- d[,one(0, 0, 1, 1, n, m), by=.(m, n, reps)]
  saveRDS(r, 'sim1.rds')
}
leg <- list(title='Bin Size')
g <- function(n, lr) {
  f <- lowess(n, lr, iter=0)
  f <- approx(f, xout=seq(20, 1000, by=5))
  list(n=f$x, lr=f$y)
}
sm_lr <- r[, g(n, lr), by=.(m)]
yl <- expression(paste('Mean LR ', chi^2))
ylm <- c(1.75, 4.25)
plt(lr ~ n | factor(m), type='l',
    ylab=yl, ylim=ylm, legend=leg, data=sm_lr[m < 7])
plt(lr ~ n | factor(m), type='l',
    ylab=yl, ylim=ylm, legend=leg, data=sm_lr[m >= 7 & m < 12])
plt(lr ~ n | factor(m), type='l',
    ylab=yl, ylim=ylm, legend=leg, data=sm_lr[m %in% c(12, 14, 16, 18, 20)])
```

The LR $\chi^{2}$ for testing $H_{0}: \beta=\tau=0$ has expected value 2 under that hypothesis when it is true as it is here.  Without binning this is not achieved for any $n$, implying inaccurate type I assertion probability $\alpha$ and $p$-values.

It is important to note that in the absence of y-dependent effects, CPMs work exceptionally well for continuous $Y$ with no need for binning.  Things change when a predictor effect varies over $Y$ levels.  Such variation in effects can also be stated as a change in the scale of intercepts as $X$ changes, as we have set this up.  The reason for the problem is that with a global effect of $X$ on $Y$, information is aggregated across the whole range of $Y$.  This is also true for special cases of CPMs such as the Wilcoxon, logrank, and normal scores two-sample tests.  When $\tau$ is present, we are estimating how group differences change as a function of $Y$.  This requires local information at each point in the $Y$-range.  We can't average our way out of a sparse region as global comparisons can when $\tau$ is absent.

From the above graphs, mean LR was seldom $\leq 2$.  Let's relax the target expected value of 2 and seek the minimum bin sizes that achieve mean LR $\leq 2.15$.

```{r}
sm_lr <- sm_lr[! is.na(lr)]
g <- function(m, lr) {
  if(! any(lr <= 2.15)) NA_integer_
  else min(m[lr <= 2.15])
}
mlo <- sm_lr[, .(m = g(m, lr)), by=.(n)]
cat('No mean LR < 2.15 of 2:\n')
w[is.infinite(m), n]
```

Plot the minimum bin size needed to achieve LR < 2.15 for each simulated $n$.  Superimpose `lowess` smoothed estimates in red, the `tinyplot` `lowess` estimates in black, and rounded `lowess` smooth estimates in blue.
```{r}
plt(m ~ n, data=mlo, ylab='Minimum Bin Size for Mean LR < 2.15')
f <- mlo[, lowess(n, m, iter=0)]
lines(f, col='red')
lowess_sm <- type_loess(
           degree   = 1,
           se       = FALSE,
           family   = "symmetric",
           control  = loess.control(iterations = 1)   # -> lowess(iter = 0)
         )
plt_add(m ~ n, type=lowess_sm)
f$y <- round(f$y)
lines(f, col='blue')
binsize <- function(n) 8 - (n >= 75) - (n >= 195) - (n >= 320)
# lines(f$x, binsize(f$x), col='green')
```

Check how well a universal bin size of 5 performs for all $n$ compared to the varying minimum bin size in blue.

```{r}
sm5 <- sm_lr[m == 5]
plt(lr ~ n, type='l', ylab=yl, data=sm5)
smopt <- sm_lr[m == binsize(n)]
setorder(smopt, n)
plt_add(lr ~ n, type='l', col='blue', data=smopt)
```

Optimum bin size only improved the null mean of the LR $\chi^2$ statistic when $n < 200$, and the improvement was not very consequential.  Going forward we will use a minimum bin size of 5 for all $n$.

Check type I assertion probability $\alpha$ in this same adequate binning setting.

```{r}
crit <- qchisq(0.95, 2)
raw5 <- r[m == 5]
prop <- raw5[, .(prop = mean(lr > crit)), by=.(n)]
plt(prop ~ n, type=lowess_sm, data=prop, ylab=expression(alpha), ylim=c(.04, .075))
plt_add(type=type_hline(h=0.05), col='grey80')
```

The simulated $\alpha$ as acceptably close to 0.05.  ??

Check for bias in parameter estimates when the minimum bin size is 5.

```{r}
w <- r[m == 5]
plt(beta ~ n, type=lowess_sm, data=w)
plt_add(type=type_hline(h=0), col='grey80')
plt(tau  ~ n, type=lowess_sm, data=w)
plt_add(type=type_hline(h=0), col='grey80')
```

Biases in this null situation are tiny even for small $n$ as long as the binning rule is applied.
