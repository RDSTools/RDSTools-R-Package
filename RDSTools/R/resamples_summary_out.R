resamples_summary_out = function(data){

  n.samples = data$Freq
  b.mean = round(mean(n.samples),1)
  b.sd = round(sd(n.samples),1)
  b.min = round(min(n.samples),1)
  b.max = round(max(n.samples),1)
  b.first.quartile = round(quantile(n.samples, 0.25),1)
  b.median = round(median(n.samples),1)
  b.third.quartile = round(quantile(n.samples, 0.75),1)

  values = c(b.min, b.first.quartile,
             b.median, b.third.quartile, b.max, b.mean, b.sd)
  statistics = c('Min', '1st Qu', 'Median', '3rd Qu', 'Max', 'Mean', 'SD')

  resamples_out = data.frame(
    Statistic = statistics,
    Values = as.numeric(values)
  )

  return(resamples_out)

}
