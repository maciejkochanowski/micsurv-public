# Upper bounds for E[(Z-t)_+^5], standard normal Z, t = (-64:112)/16.
# Rational certificate and table generator in the article replication kit,
# validation/bands-moments.py. The added decimal unit covers input rounding.
mdc_moment5 <- c(
    1.724000001513e3,1.615990052397e3,1.513672823899e3,1.416810135929e3,
    1.325170903756e3,1.238531023575e3,1.156673258076e3,1.079387122013e3,
    1.006468767779e3,9.377208709807e2,8.729525160305e2,8.119790817244e2,
    7.546221268458e2,7.007092757712e2,6.500741040887e2,6.025560242313e2,
    5.580001711285e2,5.162572878793e2,4.771836114518e2,4.406407584147e2,
    4.064956107073e2,3.746202014557e2,3.448916008435e2,3.171918020490e2,
    2.914076072586e2,2.674305137728e2,2.451566002195e2,2.244864128934e2,
    2.053248522418e2,1.875810595219e2,1.711683036558e2,1.560038683129e2,
    1.420089392543e2,1.291084919769e2,1.172311796982e2,1.063092217289e2,
    9.627829228302e1,8.707740978173e1,7.864882670961e1,7.093792009026e1,
    6.389308264963e1,5.746561474273e1,5.160961712342e1,4.628188464165e1,
    4.144180095717e1,3.705123436305e1,3.307443481576e1,2.947793227258e1,
    2.623043643914e1,2.330273803304e1,2.066761167018e1,1.829972048190e1,
    1.617552257057e1,1.427317941068e1,1.257246630048e1,1.105468496659e1,
    9.702578420321e0,8.500248159868e0,7.433073806633e0,6.487635258049e0,
    5.651637431302e0,4.913837664561e0,4.263975833286e0,3.692707229675e0,
    3.191538243213e0,2.752764869751e0,2.369414065708e0,2.035187952952e0,
    1.744410868802e0,1.491979244560e0,1.273314285149e0,1.084317411882e0,
    9.213284203194e-1,7.810862956111e-1,6.606926188201e-1,5.575774895797e-1,
    4.694678830506e-1,3.943583526724e-1,3.304839846225e-1,2.762955052566e-1,
    2.304364391268e-1,1.917222124421e-1,1.591210950458e-1,1.317368731016e-1,
    1.087931446600e-1,8.961913107637e-2,7.363689879927e-2,6.034988828114e-2,
    4.933264961138e-2,4.022168784475e-2,3.270732483166e-2,2.652648855891e-2,
    2.145634550802e-2,1.730869625353e-2,1.392505938453e-2,1.117237377111e-2,
    8.939254149837e-3,7.132739914645e-3,5.675481819048e-3,4.503315982512e-3,
    3.563179108838e-3,2.811323140318e-3,2.211791663756e-3,1.735124236646e-3,
    1.357258402349e-3,1.058602505795e-3,8.232555041932e-4,6.383527929629e-4,
    4.935196410236e-4,3.804161604502e-4,2.923598338256e-4,2.240135010862e-4,
    1.711283798686e-4,1.303331739238e-4,9.896162802184e-5,7.491202997871e-5,
    5.653315585780e-5,4.253201747329e-5,3.189951586413e-5,2.385074350815e-5,
    1.777722392942e-5,1.320884134551e-5,9.783605485657e-6,7.223727118893e-6,
    5.316756662011e-6,3.900769088911e-6,2.852769971397e-6,2.079655782616e-6,
    1.511191774481e-6,1.094577305729e-6,7.902553345406e-7,5.686932309782e-7,
    4.079189486079e-7,2.916423251156e-7,2.078278816621e-7,1.476146532674e-7,
    1.045017163544e-7,7.373635030086e-8,5.185613655426e-8,3.634754641781e-8,
    2.539233593631e-8,1.767987067626e-8,1.226876129770e-8,8.485236524054e-9,
    5.848779614528e-9,4.017918858151e-9,2.750858571572e-9,1.876995446224e-9,
    1.276388114583e-9,8.650150072037e-10,5.842284908137e-10,3.932393063286e-10,
    2.637807910737e-10,1.763349829382e-10,1.174735059881e-10,7.799102692622e-11,
    5.160000927257e-11,3.402143116337e-11,2.235374606967e-11,1.463660352002e-11,
    9.550364347216e-12,6.209928935652e-12,4.023813541073e-12,2.598191200455e-12,
    1.671798645740e-12,1.071948783391e-12,6.849185896537e-13,4.360902847542e-13,
    2.766840593267e-13,1.749282314137e-13,1.102050562927e-13,6.918418565236e-14,
    4.327865239952e-14,2.697740253368e-14,1.675652665057e-14,1.037106445070e-14,
    6.396113435370e-15)

# Pinelis (2006), theorem 2.1 and corollary 2.2. If independent centred
# increments have fixed conditional range widths d_j, use V=sum(d_j^2).
# The comparison with a standard normal holds for every fixed t in the
# table. Minimize over these design-only critical values before seeing data.
pinelis_margin <- function(V,eta) {
    if (length(V)!=1L || !is.finite(V) || V<0 || any(!is.finite(eta) | eta<=0 | eta>=1))
        stop("Invalid range mass or tail allocation.")
    t <- (-64:112)/16
    one <- function(p) {
        h <- sqrt(-2*log(p))
        if (p<1e-12 || p>.5) return(h)
        x <- t+(mdc_moment5/p)^.2
        k <- which.min(x)
        # Verify the upper bracket with five products. The slack exceeds
        # product roundoff under IEEE double arithmetic. Reject unsafe roots.
        upper <- x[k]+1e-10
        a <- upper-t[k]
        if (a<=0 || p*a*a*a*a*a < mdc_moment5[k]*(1+1e-12)) return(h)
        min(h,upper)
    }
    sqrt(V)/2*vapply(eta,one,numeric(1))
}

mdc_count_design <- function(st,adjustment,standardize,id) {
    # Eligibility depends on integer design totals alone. Comparing w/n
    # after aggregation can make the decision depend on cell compression.
    if (!is.null(id) || adjustment!="strata") return(FALSE)
    a <- st$n_reference[st$supported]
    b <- st$n_comparison[st$supported]
    length(a)>0L && sum(a)<=1e9 && all(a==b) &&
        (standardize=="pooled" || all(a==a[1]))
}

mdc_count_lower <- function(k,m,alpha) {
    # Hoeffding (1956): at k-1 >= E(K), the corresponding binomial
    # upper tail bounds Pr(K>=k) for independent Bernoulli variables.
    if (k==0) return(0)
    cap <- (k-1)/m
    v <- suppressWarnings(stats::qbeta(alpha,k,m-k+1))
    if (!is.finite(v)) return(0)
    v <- max(0,min(cap,v)-1e-12)
    if (isTRUE(stats::pbeta(v,k,m-k+1)<=alpha)) v else 0
}

mdc_method <- function(inference,used,cdf_intersection=FALSE) {
    name <- switch(used,
        hoeffding="Simultaneous bounded differences (Bonferroni over thresholds and tails)",
        adaptive="Fixed-design e-value mixture (simultaneous Bonferroni bands)",
        pinelis="Pinelis and Hoeffding design bound (simultaneous Bonferroni bands)",
        count="Independent equal-weight count inversion (simultaneous Bonferroni bands)",
        cluster_bootstrap="Studentized cluster bootstrap (simultaneous max-|t| band over threshold endpoints)",
        stop("Unknown band method."))
    if (inference=="count" && used!="count")
        name <- paste(name,"[count inversion unavailable for this design]")
    if (cdf_intersection) name <- paste(name,"with joint CDF intersection requested")
    name
}
