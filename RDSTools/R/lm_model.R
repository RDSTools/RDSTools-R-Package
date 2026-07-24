########## LM model ################
lm_model = function(data, formula, weight = NULL){

  if(!is.null(weight)){
    new_env = new.env(parent = environment(formula))
    new_env$weight = weight
    new_env$data = data
    environment(formula) = new_env
    out = lm(formula = formula, data = data, weights = data[[weight]])
    return(out)
  }

  else{
    new_env = new.env(parent = environment(formula))
    new_env$data = data
    environment(formula) = new_env
    out = lm(formula = formula, data = data)
    return(out)
  }
}
#######################################
