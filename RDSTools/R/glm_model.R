############# GLM model #############################
glm_model = function(data, formula, weight = NULL){

  if(!is.null(weight)){
    new_env = new.env(parent = environment(formula))
    new_env$weight = weight
    new_env$data = data
    environment(formula) = new_env
    out = glm(formula = formula, data = data, weights = data[[weight]],
              family = binomial(link = 'logit'))
    return(out)
  }

  else{
    new_env = new.env(parent = environment(formula))
    new_env$data = data
    environment(formula) = new_env
    out = glm(formula = formula, data = data,
              family = binomial(link = 'logit'))
    return(out)

  }
}
#######################################################
