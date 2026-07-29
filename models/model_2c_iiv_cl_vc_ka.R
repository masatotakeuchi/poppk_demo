model_2c_iiv_cl_vc_ka <- function() {
  ini({
    lka <- log(1.0)
    lcl <- log(7.0)
    lvc <- log(30)
    lq <- log(10)
    lvp <- log(70)

    eta.ka ~ 0.20
    eta.cl ~ 0.10
    eta.vc ~ 0.08

    add.sd <- c(1e-5, 0.02, 0.5)
    prop.sd <- c(1e-4, 0.20, 1)
  })
  model({
    ka <- exp(lka + eta.ka)
    cl <- exp(lcl + eta.cl)
    vc <- exp(lvc + eta.vc)
    q <- exp(lq)
    vp <- exp(lvp)

    linCmt() ~ add(add.sd) + prop(prop.sd)
  })
}
