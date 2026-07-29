model_1c_base <- function() {
  ini({
    lka <- log(1.0)
    lcl <- log(7.0)
    lv <- log(100)

    eta.ka ~ 0.20
    eta.cl ~ 0.10
    eta.v ~ 0.10

    add.sd <- c(1e-5, 0.02, 0.5)
    prop.sd <- c(1e-4, 0.20, 1)
  })
  model({
    ka <- exp(lka + eta.ka)
    cl <- exp(lcl + eta.cl)
    v <- exp(lv + eta.v)

    linCmt() ~ add(add.sd) + prop(prop.sd)
  })
}
