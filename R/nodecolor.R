##' @export
nodecolor <- function(object, var, ..., value) UseMethod("nodecolor")

##' @export
`nodecolor<-` <-
function(object,var,...,value) UseMethod("nodecolor<-")

# Set (or get) the rendering attributes of the nodes. Called with only
# 'object' and 'var', the fill colors of the nodes are returned.
nodecolor_set <- function(object, var, border, labcol, shape, lwd, value,
                          setattr, getattr) {
  if (inherits(var,"formula")) var <- all.vars(var)
  if (missing(value) && missing(border) && missing(labcol) &&
      missing(shape) && missing(lwd)) {
    res <- getattr("fill")
    if (is.null(res)) return(NULL)
    return(res[intersect(var, names(res))])
  }
  if (length(var)==0) return(object)
  if (!missing(value)) {
    if (length(value)==0) return(object)
    object <- setattr(object, "fill", var, value)
  }
  if (!missing(border))
    object <- setattr(object, "col", var, border)
  if (!missing(shape))
    object <- setattr(object, "shape", var, shape)
  if (!missing(labcol))
    object <- setattr(object, "textCol", var, labcol)
  if (!missing(lwd))
    object <- setattr(object, "lwd", var, lwd)
  return(object)
}

##' @export
nodecolor.lvm <-
  function(object, var=vars(object), border, labcol, shape, lwd, ..., value) {
    nodecolor_set(object, var, border, labcol, shape, lwd, value,
                  setattr=function(object, attr, var, val) {
                    object$noderender[[attr]][var] <- val
                    object
                  },
                  getattr=function(attr) object$noderender[[attr]])
  }

##' @export
nodecolor.default <-
  function(object, var=vars(object), border, labcol, shape, lwd, ..., value) {
    nodecolor_set(object, var, border, labcol, shape, lwd, value,
                  setattr=function(object, attr, var, val)
                    addattr(object, attr=attr, var=var, val=val),
                  getattr=function(attr) addattr(object, attr))
  }

##' @export
`nodecolor<-.lvm` <-
  function(object, var=vars(object), ..., value) {
    if (length(var)>0 & length(value)>0)
      object <- nodecolor.lvm(object, var=var, ..., value=value)
    return(object)
  }

##' @export
`nodecolor<-.default` <-
  function(object, var=vars(object), ..., value) {
    if (length(var)>0 & length(value)>0)
      object <- nodecolor.default(object, var=var, ..., value=value)
    return(object)
  }
