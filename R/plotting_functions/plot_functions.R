

plot_dQ_box_lvls <- function(dQ_list, met_names, n_cal, prob_lvls_PI, av_CQuant=NULL, sep_by=c('method','conf_lvl'),
                             resid_dQ=FALSE, factorize=TRUE, strip.position="top", hide_ylab=FALSE, outlier_p=1){
  sep_by <- match.arg(sep_by)
  
  if(!is.null(av_CQuant)){
    if(length(av_CQuant)!=ncol(dQ_list[[1]])){stop('Wrong size for av_CQuant.')}
    av_CQuantM <- matrix(av_CQuant, nrow=nrow(dQ_list[[1]]), ncol=ncol(dQ_list[[1]]), byrow=TRUE)
    
    for (i in seq_along(dQ_list)){
      dQ_list[[i]] <- dQ_list[[i]]/av_CQuantM
    }
    
    if(resid_dQ){
      y_lab_dQ <- 'Relative av. dQ residuals'
    }else{
      y_lab_dQ <- 'Relative dQ'
    }
  }else{
    if(resid_dQ){
      y_lab_dQ <- 'Av. dQ residuals'
    }else{
      y_lab_dQ <- 'dQ'
    }
  }
  
  df_list <- list()
  for (i in seq_along(dQ_list)){
    df_list[[i]] <- as_tibble(dQ_list[[i]]) %>%
      tidyr::gather(key="Conf_level", value="dQ", everything(), factor_key=factorize)
    df_list[[i]]$method <- met_names[i]
  }
  
  df <- bind_rows(df_list)
  
  df$method <- factor(df$method, levels=c(met_names))
  
  # show_Empirical <- prob_lvls_PI <= 1 - 1/(n_cal+1)
  if(outlier_p<1){
    ylimu <- stats::quantile(abs(df$dQ[is.finite(df$dQ)]), outlier_p)
  }else{
    ylimu <- max(abs(df$dQ[is.finite(df$dQ)]))
  }
  
  boxplot_col <- my_palette$blue #'blue'
  mean_col <- my_palette$red #'red'
  
  if(hide_ylab){y_lab_dQ <- NULL}
  
  namean <- function(x, ...){(mean(x, ..., na.rm=TRUE))}
  
  if(sep_by=='method'){
    dQ_plot <- df %>% 
      ggplot(aes_string(x="Conf_level", y="dQ", group="Conf_level")) +
      geom_hline(yintercept=0, linetype='dashed') +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) +
      scale_y_continuous(expand=c(0.02,0), limits=c(-ylimu,ylimu)) + labs(title=NULL, x="Confidence level (alpha)", y=y_lab_dQ) +
      expand_limits(y=c(-ylimu,ylimu)) +
      facet_wrap(~.data[["method"]], scales="fixed", ncol=min(length(dQ_list),5), strip.position=strip.position)# + theme(legend.position=legend.position)
  } else {
    dQ_plot <- df %>% 
      ggplot(aes_string(x="method", y="dQ", group="method")) +
      geom_hline(yintercept=0, linetype='dashed') +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) +
      scale_y_continuous(expand=c(0.02,0), limits=c(-ylimu,ylimu)) + labs(title=NULL, x="Method", y=y_lab_dQ) +
      expand_limits(y=c(-ylimu,ylimu)) +
      facet_wrap(~.data[["Conf_level"]], scales="fixed", ncol=min(length(dQ_list),5), strip.position=strip.position) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) # + theme(legend.position=legend.position)
  }
  
  dQ_plot <- dQ_plot + if(factorize | sep_by=='conf_lvl'){scale_x_discrete(expand=c(0.02,0))}else{scale_x_continuous(expand=c(0.02,0))}
  if(is.null(strip.position)){dQ_plot <- dQ_plot + theme(strip.text.x = element_blank())}
  return(dQ_plot)
}


plot_coverage_box_lvls <- function(covr_list, met_names, n_cal, prob_lvls_PI, sep_by=c('method','conf_lvl'),
                                   factorize=TRUE, strip.position="top", hide_ylab=FALSE, outlier_p=1, log_stretch=0){
  sep_by <- match.arg(sep_by)
  
  y_lab_Covr <- 'Test coverage'
  
  df_list <- list()
  for (i in seq_along(covr_list)){
    df_list[[i]] <- as_tibble(covr_list[[i]]) %>%
      tidyr::gather(key="Conf_level", value="Covr", everything(), factor_key=factorize)
    df_list[[i]]$method <- met_names[i]
  }
  
  df <- bind_rows(df_list)
  
  df$method <- factor(df$method, levels=c(met_names))
  
  
  if(outlier_p<1){
    ylimd <- stats::quantile(df$Covr[is.finite(df$Covr)], 1-outlier_p)
  }else{
    ylimd <- min(df$Covr[is.finite(df$Covr)])
  }
  
  boxplot_col <- my_palette$blue #'blue'
  mean_col <- my_palette$red #'red'
  
  if(hide_ylab){y_lab_Covr <- NULL}
  
  namean <- function(x, ...){(mean(x, ..., na.rm=TRUE))}
  
  logp1_ticks <- c(seq(9)/10, 1-10^seq(-2,-5,-1))
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){1-log(log_stretch-x*log_stretch+1)}, 
                                   inverse=function(x){-(exp(1-x)-log_stretch-1)/log_stretch}, domain=c(-0,1),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  lvl_names <- roundm(log10(1-c(prob_lvls_PI)),2)
  lvl_names <- paste0("1e", lvl_names)
  ablines <- data.frame(intercepts=c(prob_lvls_PI), slopes=rep(0,length(prob_lvls_PI)),
                        Conf_level=factor(c(lvl_names), levels=c(lvl_names)))
  
  if(sep_by=='method'){
    covr_plot <- df %>% 
      ggplot(aes_string(x="Conf_level", y="Covr", group="Conf_level")) +
      geom_hline(yintercept=c(prob_lvls_PI), linetype='dashed') +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) + 
      labs(title=NULL, x="Confidence level (alpha)", y=y_lab_Covr) +
      expand_limits(y=c(ylimd,1)) +
      facet_wrap(~.data[["method"]], scales="fixed", ncol=min(length(covr_list), 5), strip.position=strip.position)# + theme(legend.position=legend.position)
  } else {
    covr_plot <- df %>% 
      ggplot(aes_string(x="method", y="Covr", group="method")) +
      geom_hline(data=ablines, aes(yintercept=intercepts), linetype='dashed', linewidth=1, show.legend=FALSE) +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) + 
      labs(title=NULL, x="Method", y=y_lab_Covr) +
      expand_limits(y=c(ylimd,1)) +
      # facet_grid(.~Conf_level, scales="fixed") + 
      facet_wrap(~Conf_level, scales="fixed", ncol=min(length(covr_list), 5), strip.position=strip.position) + #, labeller=label_parsed
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))# + theme(legend.position=legend.position)
  }
  
  if(log_stretch>0){
    covr_plot <- covr_plot + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0), limits=c(ylimd,1))
  }else{
    covr_plot <- covr_plot + scale_y_continuous(expand=c(0.02,0), limits=c(ylimd,1))
  }
  
  covr_plot <- covr_plot + if(factorize | sep_by=='conf_lvl'){scale_x_discrete(expand=c(0.02,0))}else{scale_x_continuous(expand=c(0.02,0))}
  if(is.null(strip.position)){covr_plot <- covr_plot + theme(strip.text.x = element_blank())}
  return(covr_plot)
}



plot_dQ_box_lvls_calsize <- function(dQ_list, met_names, n_cal_names, prob_lvls_PI, av_CQuant=NULL, sep_by=c('method','conf_lvl'),
                                     resid_dQ=FALSE, strip.position="top", hide_ylab=FALSE, fixlims=TRUE, outlier_p=1){
  sep_by <- match.arg(sep_by)
  
  if(is.expression(n_cal_names)){
    facet_labeller <- ggplot2::label_parsed
  }else{
    # facet_labeller <- ggplot2::label_value 
    n_cal_names <- as.expression(n_cal_names)
    facet_labeller <- ggplot2::label_parsed
  }
  
  if(!is.null(av_CQuant)){
    if(length(av_CQuant[[1]])!=ncol(dQ_list[[1]][[1]])){stop('Wrong size for av_CQuant.')}
    
    for (i in seq_along(dQ_list)){
      for (j in seq_along(dQ_list[[i]])){
        av_CQuantM <- matrix(av_CQuant[[j]], nrow=nrow(dQ_list[[i]][[j]]), ncol=ncol(dQ_list[[i]][[j]]), byrow=TRUE)
        dQ_list[[i]][[j]] <- dQ_list[[i]][[j]]/av_CQuantM
      }
    }
    
    if(resid_dQ){
      y_lab_dQ <- 'Relative av. dQ residuals'
    }else{
      y_lab_dQ <- 'Relative dQ'
    }
  }else{
    if(resid_dQ){
      y_lab_dQ <- 'Av. dQ residuals'
    }else{
      y_lab_dQ <- 'dQ'
    }
  }
  
  df_list <- list()
  for (i in seq_along(dQ_list)){ # met_names
    # TODO check length
    for (j in seq_along(dQ_list[[i]])){ # n_cal_names
      #TODO check length
      dQ_t <- as_tibble(dQ_list[[i]][[j]]) %>%
        tidyr::gather(key="Conf_level", value="dQ", everything(), factor_key=TRUE)
      dQ_t$method <- met_names[i]
      dQ_t$n_cal <- factor(n_cal_names[j], levels=c(n_cal_names))
      df_list <- c(df_list, list(dQ_t))
    }
  }
  
  df <- bind_rows(df_list)
  
  df$method <- factor(df$method, levels=c(met_names))
  # df$n_cal <- factor(df$n_cal, levels=c(n_cal_names))
  df$Conf_level <- factor(df$Conf_level, levels=c("0.2",paste0("1e", seq(-1,-10,-0.5))))
  if(sep_by=='method'){
    lvl_nm_map <- latex2exp::TeX(c("$0.2$", paste0("$10^{", seq(-1,-10,-0.5),"}$")))
  }else{
    lvl_nm_map <- latex2exp::TeX(c("$0.2$", paste0("$\\alpha = 10^{", seq(-1,-10,-0.5),"}$")))
  }
  names(lvl_nm_map) <- c("0.2",paste0("1e", seq(-1,-10,-0.5)))
  levels(df$Conf_level) <- lvl_nm_map
  
  # show_Empirical <- prob_lvls_PI <= 1 - 1/(n_cal+1)
  if(outlier_p<1){
    ylimu <- stats::quantile(abs(df$dQ[is.finite(df$dQ)]), outlier_p)
  }else{
    ylimu <- max(abs(df$dQ[is.finite(df$dQ)]))
  }
  
  boxplot_col <- my_palette$blue #'blue'
  mean_col <- my_palette$red #'red'
  
  if(hide_ylab){y_lab_dQ <- NULL}
  
  namean <- function(x, ...){(mean(x, ..., na.rm=TRUE))}
  
  if(sep_by=='method'){
    levels(df$method) <- as.expression(stringr::str_replace_all(levels(df$method),' ','~'))
    dQ_plot <- df %>% 
      ggplot(aes_string(x="Conf_level", y="dQ", group="Conf_level")) + # TODO col
      geom_hline(yintercept=0, linetype='dashed') +
      geom_violin(width=1, color="grey", alpha=0.5) +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      geom_blank(aes(y=-dQ)) + 
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) +
      # scale_y_continuous(expand=c(0.02,0), limits=c(-ylimu,ylimu)) + expand_limits(y=c(-ylimu,ylimu)) +
      labs(title=NULL, x="Confidence level (alpha)", y=y_lab_dQ) +
      facet_grid(n_cal~method, scales="free_y", labeller=facet_labeller) # "fixed" "free_x" "free_y"
    # facet_wrap(~.data[["method"]], scales="fixed", ncol=min(length(dQ_list),5), strip.position=strip.position)# + theme(legend.position=legend.position)
  } else {
    dQ_plot <- df %>% 
      ggplot(aes_string(x="method", y="dQ", group="method")) + # TODO col
      geom_hline(yintercept=0, linetype='dashed') +
      geom_violin(width=1, color="grey", alpha=0.5) +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      geom_blank(aes(y=-dQ)) + 
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) +
      # scale_y_continuous(expand=c(0.02,0), limits=c(-ylimu,ylimu)) + expand_limits(y=c(-ylimu,ylimu)) +
      labs(title=NULL, x="Method", y=y_lab_dQ) +
      facet_grid(n_cal~Conf_level, scales="free_y", labeller=facet_labeller) # + # "fixed" "free_x" "free_y"
      # facet_wrap(~.data[["Conf_level"]], scales="fixed", ncol=min(length(dQ_list),5), strip.position=strip.position) +
      # theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) # + theme(legend.position=legend.position)
  }
  if(fixlims){
    dQ_plot <- dQ_plot + scale_y_continuous(expand=c(0.02,0), limits=c(-ylimu,ylimu)) + expand_limits(y=c(-ylimu,ylimu))
  }else{
    dQ_plot <- dQ_plot + scale_y_continuous(expand=c(0.02,0))
  }
  
  if(sep_by=='conf_lvl'){
    dQ_plot <- dQ_plot + scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45)) #, n.dodge=2
  }else{
    dQ_plot <- dQ_plot + scale_x_discrete(expand=c(0.02,0), labels=function(x){parse(text=x)})
  }
  if(is.null(strip.position)){dQ_plot <- dQ_plot + theme(strip.text.x = element_blank())}
  return(dQ_plot)
}


plot_coverage_box_lvls_calsize <- function(covr_list, met_names, n_cal_names, prob_lvls_PI, sep_by=c('method','conf_lvl'),
                                           strip.position="top", hide_ylab=FALSE, fixlims=TRUE, outlier_p=1, log_stretch=0){
  sep_by <- match.arg(sep_by)
  
  if(is.expression(n_cal_names)){
    facet_labeller <- ggplot2::label_parsed
  }else{
    # facet_labeller <- ggplot2::label_value 
    n_cal_names <- as.expression(n_cal_names)
    facet_labeller <- ggplot2::label_parsed
  }
  
  y_lab_Covr <- 'Test coverage'
  
  df_list <- list()
  for (i in seq_along(covr_list)){ # met_names
    # TODO check length
    for (j in seq_along(covr_list[[i]])){ # n_cal_names
      #TODO check length
      covr_t <- as_tibble(covr_list[[i]][[j]]) %>%
        tidyr::gather(key="Conf_level", value="Covr", everything(), factor_key=TRUE)
      covr_t$method <- met_names[i]
      covr_t$n_cal <- factor(n_cal_names[j], levels=c(n_cal_names))
      df_list <- c(df_list, list(covr_t))
    }
  }
  
  df <- bind_rows(df_list)
  
  df$method <- factor(df$method, levels=c(met_names))
  # df$n_cal <- factor(df$n_cal, levels=c(n_cal_names))
  df$Conf_level <- factor(df$Conf_level, levels=c("0.2",paste0("1e", seq(-1,-10,-0.5))))
  if(sep_by=='method'){
    lvl_nm_map <- latex2exp::TeX(c("$0.2$", paste0("$10^{", seq(-1,-10,-0.5),"}$")))
  }else{
    lvl_nm_map <- latex2exp::TeX(c("$0.2$", paste0("$\\alpha = 10^{", seq(-1,-10,-0.5),"}$")))
  }
  names(lvl_nm_map) <- c("0.2",paste0("1e", seq(-1,-10,-0.5)))
  levels(df$Conf_level) <- lvl_nm_map
  
  
  if(outlier_p<1){
    ylimd <- stats::quantile(df$Covr[is.finite(df$Covr)], 1-outlier_p)
  }else{
    ylimd <- min(df$Covr[is.finite(df$Covr)])
  }
  
  boxplot_col <- my_palette$blue #'blue'
  mean_col <- my_palette$red #'red'
  
  if(hide_ylab){y_lab_Covr <- NULL}
  
  namean <- function(x, ...){(mean(x, ..., na.rm=TRUE))}
  
  logp1_ticks <- c(seq(9)/10, 1-10^seq(-2,-5,-1))
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){1-log(log_stretch-x*log_stretch+1)}, 
                                   inverse=function(x){-(exp(1-x)-log_stretch-1)/log_stretch}, domain=c(-0,1),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  lvl_names <- roundm(log10(1-c(prob_lvls_PI)),2)
  lvl_names <- paste0("1e", lvl_names)
  ablines <- data.frame(intercepts=c(prob_lvls_PI), slopes=rep(0,length(prob_lvls_PI)),
                        Conf_level=factor(c(lvl_names), levels=c(lvl_names)))
  levels(ablines$Conf_level) <- lvl_nm_map[levels(ablines$Conf_level)]
  
  if(sep_by=='method'){
    levels(df$method) <- as.expression(stringr::str_replace_all(levels(df$method),' ','~'))
    covr_plot <- df %>% 
      ggplot(aes_string(x="Conf_level", y="Covr", group="Conf_level")) +
      geom_hline(yintercept=c(prob_lvls_PI), linetype='dashed') +
      geom_violin(width=1, color="grey", alpha=0.5) +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) + 
      labs(title=NULL, x="Confidence level (alpha)", y=y_lab_Covr) +
      # expand_limits(y=c(ylimd,1)) +
      facet_grid(n_cal~method, scales="free_y", labeller=facet_labeller) # "fixed" "free_x"
    # facet_wrap(~.data[["method"]], scales="fixed", ncol=min(length(covr_list), 5), strip.position=strip.position)# + theme(legend.position=legend.position)
  } else {
    covr_plot <- df %>% 
      ggplot(aes_string(x="method", y="Covr", group="method")) +
      geom_hline(data=ablines, aes(yintercept=intercepts), linetype='dashed', linewidth=1, show.legend=FALSE) +
      geom_violin(width=1, color="grey", alpha=0.5) +
      stat_boxplot(geom = "errorbar", width=0.5, color=boxplot_col) +
      geom_boxplot(width=0.75, color=boxplot_col, alpha=0.6) +
      stat_summary(fun=namean, geom="point", shape=18, size=4, color=mean_col, fill=mean_col) + 
      labs(title=NULL, x="Method", y=y_lab_Covr) +
      # expand_limits(y=c(ylimd,1)) +
      facet_grid(n_cal~Conf_level, scales="free_y", labeller=facet_labeller) # + # "fixed" "free_x"
      # facet_wrap(~Conf_level, scales="fixed", ncol=min(length(covr_list), 5), strip.position=strip.position) + #, labeller=label_parsed
      # theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))# + theme(legend.position=legend.position)
  }
  if(fixlims){
    covr_plot <- covr_plot + expand_limits(y=c(ylimd,1))
    if(log_stretch>0){
      covr_plot <- covr_plot + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0), limits=c(ylimd,1))
    }else{
      covr_plot <- covr_plot + scale_y_continuous(expand=c(0.02,0), limits=c(ylimd,1))
    }
  }else{
    covr_plot <- covr_plot + expand_limits(y=c(0.9999,1))
    if(log_stretch>0){
      covr_plot <- covr_plot + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))
    }else{
      covr_plot <- covr_plot + scale_y_continuous(expand=c(0.02,0))
    }
  }
  
  if(sep_by=='conf_lvl'){
    covr_plot <- covr_plot + scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))
  }else{
    covr_plot <- covr_plot + scale_x_discrete(expand=c(0.02,0), labels=function(x){parse(text=x)})
  }
  if(is.null(strip.position)){covr_plot <- covr_plot + theme(strip.text.x = element_blank())}
  return(covr_plot)
}



plot_pred_vs_dQpred <- function(preds, dQpreds, return_level, PoT_quantile, empirical_quantile,
                                       y_lab=latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs=NULL,
                                       Date_index=NULL, int_index=seq_along(preds), date_breaks="3 month", date_minor_breaks="1 day",
                                       event_dates=NULL, legend.position="bottom", color_met=my_palette_methods[["EQRN"]]){
  ablines <- data.frame(intercepts=c(return_level, PoT_quantile, empirical_quantile), slopes=c(0,0,0),
                        cols=c("Block-Maxima","PoT","Empirical"))
  lims <- c(min(preds, return_level, PoT_quantile, empirical_quantile),
            max(preds, return_level, PoT_quantile, empirical_quantile, y_obs))
  df <- data.frame(id=int_index, Prediction=preds, Conformal=dQpreds, Met_y="Observations")
  if(!is.null(y_obs)){
    y_masked <- y_obs
    y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
    df$y_ex <- y_obs
  }
  if(!is.null(Date_index)){
    df$Date <- Date_index
    df$x_ind <- Date_index
    df <- df %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="Date", color=NULL, linetype=NULL) +
      scale_x_date(date_breaks=date_breaks, date_minor_breaks = date_minor_breaks, date_labels = "%Y %b", expand=c(0.01,0))
  }else{
    df$x_ind <- int_index
    df <- df %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="id", color=NULL, linetype=NULL)
  }
  ep_plot <- ep_plot + scale_color_manual(values = c("Prediction"=color_met, "Conformal"=my_palette$green,"Block-Maxima"=my_palette$red,
                                                     "PoT"=my_palette_methods[["Uncond"]],"Empirical"=my_palette$light_blue)) + #, guide=guide_legend(reverse=TRUE)) +
    scale_linetype_manual(values=c("Prediction"="solid","Conformal"="solid","Block-Maxima"="twodash","PoT"="dotted","Empirical"="dotted")) +
    geom_abline(data=ablines, aes(intercept=intercepts, slope=slopes, col=cols, linetype=cols), linewidth=1, show.legend=FALSE) +
    geom_point(data=filter(df, x_ind %in% event_dates), shape=17, size=2) +
    expand_limits(y=lims) + scale_y_continuous(expand=c(0.02,0)) +
    theme(panel.grid.major.x=element_line(size=0.5), axis.ticks.x=element_line(size=0.5), axis.text.x=element_text(margin=margin(2,0,0,0,"pt")), legend.position=legend.position)
  if(!is.null(event_dates)){ep_plot <- ep_plot + geom_vline(xintercept=event_dates, linetype="dashed")}
  if(!is.null(y_obs)){ep_plot <- ep_plot + geom_point(aes(y=y_ex), show.legend=FALSE, color="darkslategrey", alpha=0.8)}
  return(ep_plot)
}

plot_pred_vs_dQpred_multi <- function(preds, dQ_list=NULL, Cpred_list=NULL,
                                      dQ_names=c('dQ_Empirical','dQ_GPD_safeprofile','dQ_GPD_profile_naive','dQ_GPD_profile',
                                                 'dQ_GPD_boot','dQ_GPD_delta','dQ_GPD_max','dQ_GPD_simple'),
                                      return_level, PoT_quantile, empirical_quantile,
                                      y_lab=latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs=NULL,
                                      Date_index=NULL, int_index=seq_along(preds), date_breaks="3 month", date_minor_breaks="1 day",
                                      event_dates=NULL, legend.position="bottom", color_met=my_palette_methods[["EQRN"]]){
  ablines <- data.frame(intercepts=c(return_level, PoT_quantile, empirical_quantile), slopes=c(0,0,0),
                        cols=c("Block-Maxima","PoT","Empirical"))
  lims <- c(min(preds, return_level, PoT_quantile, empirical_quantile),
            max(preds, return_level, PoT_quantile, empirical_quantile, y_obs))
  df <- list()
  for(dQ_name in dQ_names){
    if(!is.null(dQ_list)){
      Conform_pred <- preds + dQ_list[[dQ_name]]
    }else if(!is.null(Cpred_list)){
      Conform_pred <- c(Cpred_list[[dQ_name]])
    }else{
      stop("Either dQ_list or Cpred_list must be provided.")
    }
    
    df[[dQ_name]] <- data.frame(id=int_index, Prediction=preds, Conformal=Conform_pred, 
                                predtype=factor(c(dQ_name), levels=dQ_names), Met_y="Observations")
    if(!is.null(y_obs)){
      y_masked <- y_obs
      y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
      df[[dQ_name]]$y_ex <- y_obs
    }
    if(!is.null(Date_index)){
      df[[dQ_name]]$Date <- Date_index
      df[[dQ_name]]$x_ind <- Date_index
      df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    }else{
      df[[dQ_name]]$x_ind <- int_index
      df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    }
  }
  df <- bind_rows(df)
  
  if(!is.null(Date_index)){
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="Date", color=NULL, linetype=NULL) +
      scale_x_date(date_breaks=date_breaks, date_minor_breaks = date_minor_breaks, date_labels = "%Y %b", expand=c(0.01,0))
  }else{
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="id", color=NULL, linetype=NULL)
  }
  ep_plot <- ep_plot + scale_color_manual(values = c("Prediction"=color_met, "Conformal"=my_palette$green,"Block-Maxima"=my_palette$red,
                                                     "PoT"=my_palette_methods[["Uncond"]],"Empirical"=my_palette$light_blue)) + #, guide=guide_legend(reverse=TRUE)) +
    scale_linetype_manual(values=c("Prediction"="solid","Conformal"="solid","Block-Maxima"="twodash","PoT"="dotted","Empirical"="dotted")) +
    geom_abline(data=ablines, aes(intercept=intercepts, slope=slopes, col=cols, linetype=cols), linewidth=1, show.legend=FALSE) +
    geom_point(data=filter(df, x_ind %in% event_dates), shape=17, size=2) +
    expand_limits(y=lims) + scale_y_continuous(expand=c(0.02,0)) +
    theme(panel.grid.major.x=element_line(size=0.5), axis.ticks.x=element_line(size=0.5), axis.text.x=element_text(margin=margin(2,0,0,0,"pt")), legend.position=legend.position) + 
    facet_wrap(facets=vars(predtype), ncol=1, scales="fixed", strip.position="right") # "fixed" "free_x" + 
  if(!is.null(event_dates)){ep_plot <- ep_plot + geom_vline(xintercept=event_dates, linetype="dashed")}
  if(!is.null(y_obs)){ep_plot <- ep_plot + geom_point(aes(y=y_ex), show.legend=FALSE, color="darkslategrey", alpha=0.8)}
  return(ep_plot)
}

plot_pred_vs_dQpred_finalcomp <- function(preds, dQ_list=NULL, Cpred_list=NULL,
                                          dQ_names=c('dQ_Empirical','dQ_GPD_safeprofile'),
                                          return_level, PoT_quantile, empirical_quantile,
                                          y_lab=latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs=NULL,
                                          Date_index=NULL, int_index=seq_along(preds), date_breaks="3 month", date_minor_breaks="1 month",
                                          event_dates=NULL, legend.position="bottom", 
                                          colors_pdQ=c(my_palette$blue,my_palette$red,my_palette$green),
                                          linetypes_pdQ=c('solid','solid','solid')){
  ablines <- data.frame(intercepts=c(return_level, PoT_quantile, empirical_quantile), slopes=c(0,0,0),
                        cols=c("PoT","PoT_low","Empirical"))
  lims <- c(min(preds, return_level, PoT_quantile, empirical_quantile),
            max(preds, return_level, PoT_quantile, empirical_quantile, y_obs))
  df <- list()
  df[['Prediction']] <- data.frame(id=int_index, preds=preds, Method='Prediction', Met_y="Observations")
  if(!is.null(y_obs)){
    y_masked <- y_obs
    y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
    df[['Prediction']]$y_ex <- y_obs
  }
  if(!is.null(Date_index)){
    df[['Prediction']]$Date <- Date_index
    df[['Prediction']]$x_ind <- Date_index
  }else{
    df[['Prediction']]$x_ind <- int_index
  }
  for(dQ_name in dQ_names){
    if(!is.null(dQ_list)){
      Conform_pred <- preds + dQ_list[[dQ_name]]
    }else if(!is.null(Cpred_list)){
      Conform_pred <- c(Cpred_list[[dQ_name]])
    }else{
      stop("Either dQ_list or Cpred_list must be provided.")
    }
    
    # df[[dQ_name]] <- data.frame(id=int_index, Prediction=preds, Conformal=Conform_pred, 
    #                             predtype=factor(c(dQ_name), levels=dQ_names), Met_y="Observations")
    df[[dQ_name]] <- data.frame(id=int_index, preds=Conform_pred, Method=dQ_name, Met_y="Observations")
    if(!is.null(y_obs)){
      y_masked <- y_obs
      y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
      df[[dQ_name]]$y_ex <- y_obs
    }
    if(!is.null(Date_index)){
      df[[dQ_name]]$Date <- Date_index
      df[[dQ_name]]$x_ind <- Date_index
      # df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    }else{
      df[[dQ_name]]$x_ind <- int_index
      # df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
    }
  }
  df <- bind_rows(df)
  
  names(colors_pdQ) <- c('Prediction',dQ_names)
  names(linetypes_pdQ) <- c('Prediction',dQ_names)
  
  if(!is.null(Date_index)){
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="Date", color=NULL, linetype=NULL) +
      scale_x_date(date_breaks=date_breaks, date_minor_breaks = date_minor_breaks, date_labels = "%Y %b", expand=c(0.01,0))
  }else{
    ep_plot <- df %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="id", color=NULL, linetype=NULL)
  }
  ep_plot <- ep_plot + 
    scale_color_manual(values = c(colors_pdQ, "PoT"=my_palette$red,"PoT_low"=my_palette_methods[["Uncond"]],"Empirical"=my_palette$light_blue)) + #, guide=guide_legend(reverse=TRUE)) +
    scale_linetype_manual(values=c(linetypes_pdQ, "PoT"="dotted","PoT_low"="twodash","Empirical"="dotted")) +
    geom_abline(data=ablines, aes(intercept=intercepts, slope=slopes, col=cols, linetype=cols), linewidth=1, show.legend=FALSE) +
    geom_point(data=filter(df, x_ind %in% event_dates), shape=17, size=2) +
    expand_limits(y=lims) + scale_y_continuous(expand=c(0.02,0)) +
    theme(panel.grid.major.x=element_line(size=0.5), axis.ticks.x=element_line(size=0.5), axis.text.x=element_text(margin=margin(2,0,0,0,"pt")), legend.position=legend.position)
  if(!is.null(event_dates)){ep_plot <- ep_plot + geom_vline(xintercept=event_dates, linetype="dashed")}
  if(!is.null(y_obs)){ep_plot <- ep_plot + geom_point(aes(y=y_ex), show.legend=FALSE, color="darkslategrey", alpha=0.8)}
  return(ep_plot)
}

plot_pred_vs_dQpred_finalcomp_multi <- function(preds_list, dQ_list_list=NULL, Cpred_list_list=NULL,
                                                dQ_names=c('dQ_Empirical','dQ_GPD_safeprofile'), lvl_names=c('0.999','0.9999'),
                                                return_level_list, PoT_quantile_list, empirical_quantile_list,
                                                y_lab=latex2exp::TeX(r'(Discharge $\[m^3s^{-1}\]$)'), y_obs=NULL,
                                                Date_index=NULL, int_index=seq_along(preds), date_breaks="3 month", date_minor_breaks="1 month",
                                                event_dates=NULL, same_yax=FALSE, legend.position="bottom", 
                                                colors_pdQ=c(my_palette$blue,my_palette$red,my_palette$green),
                                                linetypes_pdQ=c('solid','solid','solid')){
  df_all <- list()
  ablines <- list()
  lims_d <- rep(as.double(NA), length(preds_list))
  lims_u <- rep(as.double(NA), length(preds_list))
  for(i in seq_along(preds_list)){
    preds <- preds_list[[i]]
    return_level <- return_level_list[[i]]
    PoT_quantile <- PoT_quantile_list[[i]]
    empirical_quantile <- empirical_quantile_list[[i]]
    if(!is.null(Cpred_list_list)){
      Cpred_list <- Cpred_list_list[[i]]
    }else if(!is.null(dQ_list_list)){
      dQ_list <- dQ_list_list[[i]]
    }else{
      stop("Either Cpred_list_list or dQ_list_list must be provided.")
    }

    ablines[[i]] <- data.frame(intercepts=c(return_level, PoT_quantile, empirical_quantile), slopes=c(0,0,0),
                               cols=c("PoT","PoT_low","Empirical"))
    lims_d[i] <- c(min(preds, return_level, PoT_quantile, empirical_quantile))
    lims_u[i] <- c(max(preds, return_level, PoT_quantile, empirical_quantile, y_obs))
    df <- list()
    df[['Prediction']] <- data.frame(id=int_index, preds=preds, Method='Prediction', Met_y="Observations")
    if(!is.null(y_obs)){
      y_masked <- y_obs
      y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
      df[['Prediction']]$y_ex <- y_obs
    }
    if(!is.null(Date_index)){
      df[['Prediction']]$Date <- Date_index
      df[['Prediction']]$x_ind <- Date_index
    }else{
      df[['Prediction']]$x_ind <- int_index
    }
    for(dQ_name in dQ_names){
      if(!is.null(Cpred_list_list)){
        Conform_pred <- c(Cpred_list[[dQ_name]])
      }else if(!is.null(dQ_list_list)){
        Conform_pred <- preds + dQ_list[[dQ_name]]
      }
      # df[[dQ_name]] <- data.frame(id=int_index, Prediction=preds, Conformal=Conform_pred, 
      #                             predtype=factor(c(dQ_name), levels=dQ_names), Met_y="Observations")
      df[[dQ_name]] <- data.frame(id=int_index, preds=Conform_pred, Method=dQ_name, Met_y="Observations")
      if(!is.null(y_obs)){
        y_masked <- y_obs
        y_masked[y_masked<min(return_level, PoT_quantile, empirical_quantile)] <- NA
        df[[dQ_name]]$y_ex <- y_obs
      }
      if(!is.null(Date_index)){
        df[[dQ_name]]$Date <- Date_index
        df[[dQ_name]]$x_ind <- Date_index
        # df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
      }else{
        df[[dQ_name]]$x_ind <- int_index
        # df[[dQ_name]] <- df[[dQ_name]] %>% pivot_longer(c(Prediction, Conformal), names_to = "Method", values_to = "preds")
      }
    }
    df_all[[i]] <- bind_rows(df)
    df_all[[i]]$conf_lvl <- factor(rep(lvl_names[i], nrow(df_all[[i]])), levels=c(lvl_names))
    ablines[[i]]$conf_lvl <- factor(rep(lvl_names[i], nrow(ablines[[i]])), levels=c(lvl_names))
  }
  df_all <- bind_rows(df_all)
  ablines <- bind_rows(ablines)
  lims <- c(min(lims_d), max(lims_u))
  
  names(colors_pdQ) <- c('Prediction',dQ_names)
  names(linetypes_pdQ) <- c('Prediction',dQ_names)
  
  fw_sc <- if(same_yax){"fixed"}else{"free_y"}
  
  if(!is.null(Date_index)){
    ep_plot <- df_all %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="Date", color=NULL, linetype=NULL) +
      scale_x_date(date_breaks=date_breaks, date_minor_breaks = date_minor_breaks, date_labels = "%Y %b", expand=c(0.01,0))
  }else{
    ep_plot <- df_all %>% ggplot( aes(x=x_ind, y=preds, group=Method, color=Method, linetype=Method)) + geom_line() +
      labs(y=y_lab, x="id", color=NULL, linetype=NULL)
  }
  ep_plot <- ep_plot + 
    scale_color_manual(values = c(colors_pdQ, "PoT"=my_palette$red,"PoT_low"=my_palette_methods[["Uncond"]],"Empirical"=my_palette$light_blue)) + #, guide=guide_legend(reverse=TRUE)) +
    scale_linetype_manual(values=c(linetypes_pdQ, "PoT"="dotted","PoT_low"="twodash","Empirical"="dotted")) +
    geom_abline(data=ablines, aes(intercept=intercepts, slope=slopes, col=cols, linetype=cols), linewidth=1, show.legend=FALSE) +
    geom_point(data=filter(df_all, x_ind %in% event_dates), shape=17, size=2) +
    scale_y_continuous(expand=c(0.02,0)) +
    theme(panel.grid.major.x=element_line(size=0.5), axis.ticks.x=element_line(size=0.5), axis.text.x=element_text(margin=margin(2,0,0,0,"pt")), legend.position=legend.position) + 
    facet_wrap(facets=vars(conf_lvl), ncol=1, scales=fw_sc, strip.position="right") # "fixed" "free_x" + 
  if(same_yax){ep_plot <- ep_plot + expand_limits(y=lims)}
  if(!is.null(event_dates)){ep_plot <- ep_plot + geom_vline(xintercept=event_dates, linetype="dashed")}
  if(!is.null(y_obs)){ep_plot <- ep_plot + geom_point(aes(y=y_ex), show.legend=FALSE, color="darkslategrey", alpha=0.8)}
  return(ep_plot)
}

# Exceedance plots

confPred_dQ_Cpred_select <- function(pred_model, Cpred_list_model, Cpred_type=c('dQ','Cpred'), dQ_name){
  Cpred_type <- match.arg(Cpred_type)
  
  if(Cpred_type=='Cpred'){
    C_preds <- Cpred_list_model[[paste0('Cpred_', substring(dQ_name, 4))]]
    if(nrow(pred_model)!=nrow(C_preds) | ncol(pred_model)!=ncol(C_preds)){
      stop("Dimension mismatch between pred_model and the Cpred_list_model entries in 'ConfPred_dQ_Cpred_select'.")
    }
    return(C_preds)
    
  }else if(Cpred_type=='dQ'){
    dQ_vect <- Cpred_list_model[[dQ_name]]
    if(ncol(pred_model)!=length(dQ_vect)){
      stop("Dimension mismatch between pred_model and the Cpred_list_model entries in 'ConfPred_dQ_Cpred_select'.")
    }
    return(pred_model + matrix(dQ_vect, nrow=nrow(pred_model), ncol=ncol(pred_model), byrow=TRUE))
    
  }else{
    stop("Either dQ_list or Cpred_list must be provided for each quantile model.")
  }
}

infinite_pred_entries_factor <- function(Cpred_list_model, Cpred_type=c('dQ','Cpred'), dQ_name, prop_inf_thresh=0.5){
  Cpred_type <- match.arg(Cpred_type)
  
  if(Cpred_type=='Cpred'){
    C_preds <- Cpred_list_model[[paste0('Cpred_', substring(dQ_name, 4))]]
    inf_bool_vect <- colSums(is.infinite(C_preds))/nrow(C_preds) >= prop_inf_thresh
    
  }else if(Cpred_type=='dQ'){
    dQ_vect <- Cpred_list_model[[dQ_name]]
    inf_bool_vect <- is.infinite(c(dQ_vect))
  }else{
    stop("Either dQ_list or Cpred_list must be provided for each quantile model.")
  }
  
  return(factor(ifelse(inf_bool_vect, "Infinite", "Finite"), levels=c("Finite", "Infinite")))
}

plot_exceedences_quantile_dQ <- function(pred, dQ, y, quantile_levels, quantile_lvl_names=quantile_levels, met_name='Original_prediction',
                                         log_scaling=FALSE, factorize=TRUE, legend.position="bottom"){
  
  n <- nrow(pred)
  nb_prob_lvls_predict <- length(quantile_levels)
  if(n!=length(y)){stop("Observation number mismatch between predictions and y in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=ncol(pred)){stop("Quantile levels mismatch between predictions and quantile_levels in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=length(dQ)){stop("Quantile levels mismatch between dQ and quantile_levels in 'plot_exceedences_quantile'.")}
  
  pred_dQ <- pred + matrix(c(dQ), nrow=n, ncol=nb_prob_lvls_predict, byrow=TRUE)
  
  Q_lvl_nm <- if(factorize){factor(quantile_lvl_names, levels=quantile_lvl_names)}else{quantile_lvl_names}
  
  met_names <- c("Expected", met_name, "Conformalized")
  
  df <- data.frame(Quantile=Q_lvl_nm, Expected=(1-quantile_levels)*n,
                   Pred=colSums(c(y)>pred), Conformalized=colSums(c(y)>pred_dQ),
                   Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
    rename_with(~str_replace(., "Pred", met_name)) %>%
    tidyr::gather(key="Type", value="Exceedences", all_of(met_names), factor_key=TRUE)
  
  # Replace df$Finiteness with inf_entries_conf, at df$Type=="Conformalized" and df$Quantile in quantile_lvl_names
  inf_entries_conf <- factor(ifelse(is.infinite(c(dQ)), "Infinite", "Finite"), levels=c("Finite", "Infinite"))
  names(inf_entries_conf) <- quantile_lvl_names
  df[df$Type=="Conformalized","Finiteness"] <- unname(inf_entries_conf[df[df$Type=="Conformalized",]$Quantile])
  
  # met_color <- if(met_name %in% names(my_palette_methods)) my_palette_methods[[met_name]] else my_palette$blue
  met_color <- my_palette$blue
  
  linetypes <- c("solid","dotted","dashed")
  names(linetypes) <- met_names
  color_scale <- c('black', met_color, my_palette$green)
  names(color_scale) <- met_names
  
  logp1_ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000)
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){log(x*100+1)}, inverse=function(x){(exp(x)-1)/100}, domain=c(-0,Inf),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  nex_plt <- df %>% 
    ggplot(aes(x=Quantile, y=Exceedences, group=Type, color=Type, linetype=Type, shape=Finiteness)) +
    geom_line(linewidth=1) + geom_point(size=2) + scale_linetype_manual(values=linetypes) + scale_color_manual(values=color_scale) +
    scale_shape_manual(values=c("Finite"=16, "Infinite"=4), na.value=8) + # 16 1, 13 4
    labs(title=NULL, x="Confidence level", y="Number of exceedences", color=NULL, linetype=NULL, shape=NULL) + theme(legend.position=legend.position) + 
    if(factorize){scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))}else{scale_x_continuous(expand=c(0.02,0))} #, guide=guide_axis(angle=45) #, guide=guide_axis(n.dodge=2)
  if(log_scaling){nex_plt <- nex_plt + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))}
  else{nex_plt <- nex_plt + scale_y_continuous(expand=c(0.02,0))}
  return(nex_plt)
}

plot_exceedences_quantile_dQ_multi <- function(pred, Cpred_list, Cpred_type=c('dQ','Cpred'), 
                                               dQ_names=c('dQ_Empirical','dQ_GPD_profile_naive','dQ_GPD_profile',
                                                          'dQ_GPD_boot','dQ_GPD_delta','dQ_GPD_max','dQ_GPD_simple'),
                                               y, quantile_levels, quantile_lvl_names=quantile_levels, met_name='Original_prediction', 
                                               prop_inf_thresh=0.5, log_scaling=FALSE, factorize=TRUE, nb_cols=3, legend.position="bottom"){
  
  Cpred_type <- match.arg(Cpred_type)
  n <- nrow(pred)
  nb_prob_lvls_predict <- length(quantile_levels)
  if(n!=length(y)){stop("Observation number mismatch between predictions and y in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=ncol(pred)){stop("Quantile levels mismatch between predictions and quantile_levels in 'plot_exceedences_quantile'.")}
  
  Q_lvl_nm <- if(factorize){factor(quantile_lvl_names, levels=quantile_lvl_names)}else{quantile_lvl_names}
  
  met_names <- c("Expected", met_name, "Conformalized")
  
  df <- list()
  for(dQ_name in dQ_names){
    # Conform_pred <- pred + matrix(dQ_list[[dQ_name]], nrow=n, ncol=nb_prob_lvls_predict, byrow=TRUE)
    Conform_pred <- confPred_dQ_Cpred_select(pred, Cpred_list, Cpred_type, dQ_name)
    df[[dQ_name]] <- data.frame(Quantile=Q_lvl_nm, Expected=(1-quantile_levels)*n,
                      Pred=colSums(c(y)>pred), Conformalized=colSums(c(y)>Conform_pred), 
                      predtype=factor(c(dQ_name), levels=dQ_names),
                      Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
    rename_with(~str_replace(., "Pred", met_name)) %>%
    tidyr::gather(key="Type", value="Exceedences", all_of(met_names), factor_key=TRUE)
    
    # Replace df$Finiteness with inf_entries_conf, at df$Type=="Conformalized" and df$Quantile in quantile_lvl_names
    # inf_entries_conf <- factor(ifelse(is.infinite(c(dQ_list[[dQ_name]])), "Infinite", "Finite"), levels=c("Finite", "Infinite"))
    inf_entries_conf <- infinite_pred_entries_factor(Cpred_list, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    names(inf_entries_conf) <- quantile_lvl_names
    df[[dQ_name]][df[[dQ_name]]$Type=="Conformalized","Finiteness"] <- unname(inf_entries_conf[df[[dQ_name]][df[[dQ_name]]$Type=="Conformalized",]$Quantile])
  }
  df <- bind_rows(df)
  
  # met_color <- if(met_name %in% names(my_palette_methods)) my_palette_methods[[met_name]] else my_palette$blue
  met_color <- my_palette$blue
  
  linetypes <- c("solid","dotted","dashed")
  names(linetypes) <- met_names
  color_scale <- c('black', met_color, my_palette$green)
  names(color_scale) <- met_names
  
  logp1_ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000)
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){log(x*100+1)}, inverse=function(x){(exp(x)-1)/100}, domain=c(-0,Inf),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  nex_plt <- df %>% 
    ggplot(aes(x=Quantile, y=Exceedences, group=Type, color=Type, linetype=Type, shape=Finiteness)) +
    geom_line(linewidth=1) + geom_point(size=2) + scale_linetype_manual(values=linetypes) + scale_color_manual(values=color_scale) +
    scale_shape_manual(values=c("Finite"=16, "Infinite"=4), na.value=8) + # 16 1, 13 4
    labs(title=NULL, x="Confidence level", y="Number of exceedences", color=NULL, linetype=NULL, shape=NULL) + theme(legend.position=legend.position) + 
    facet_wrap(facets=vars(predtype), ncol=min(length(dQ_names), nb_cols), scales="fixed") + # "fixed" "free_x" + 
    if(factorize){scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))}else{scale_x_continuous(expand=c(0.02,0))} #, guide=guide_axis(angle=45) #, guide=guide_axis(n.dodge=2)
  if(log_scaling){nex_plt <- nex_plt + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))}
  else{nex_plt <- nex_plt + scale_y_continuous(expand=c(0.02,0))}
  return(nex_plt)
}

plot_exceedences_quantile_dQ_multi_diff <- function(pred, Cpred_list, Cpred_type=c('dQ','Cpred'), 
                                                    dQ_names=c('dQ_Empirical','dQ_GPD_profile_naive','dQ_GPD_profile',
                                                               'dQ_GPD_boot','dQ_GPD_delta','dQ_GPD_max','dQ_GPD_simple'),
                                                    y, quantile_levels, quantile_lvl_names=quantile_levels, met_name='Original_prediction', 
                                                    type_diff=c("diff", "reldiff", "ratio"), ylim_ratio=20,
                                                    prop_inf_thresh=0.5, log_scaling=FALSE, factorize=TRUE, nb_cols=3, legend.position="bottom"){
  
  Cpred_type <- match.arg(Cpred_type)
  type_diff <- match.arg(type_diff)
  n <- nrow(pred)
  nb_prob_lvls_predict <- length(quantile_levels)
  if(n!=length(y)){stop("Observation number mismatch between predictions and y in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=ncol(pred)){stop("Quantile levels mismatch between predictions and quantile_levels in 'plot_exceedences_quantile'.")}
  
  Q_lvl_nm <- if(factorize){factor(quantile_lvl_names, levels=quantile_lvl_names)}else{quantile_lvl_names}
  
  # met_names <- c("Expected", met_name, "Conformalized")
  met_names <- c(met_name, "Conformalized")
  
  
  n_expected <- (1-quantile_levels)*n
  if(type_diff=="diff"){
    Expected <- 0
    d_covr_pred <- colSums(c(y)>pred) - n_expected
    y_lab <- "Difference in exceedences from expected"
    ylims_min <- c(-10,10)
    ylims_max <- c(-max(ylim_ratio*max(n_expected),10), max(ylim_ratio*max(n_expected),10))
  }
  if(type_diff=="reldiff"){
    Expected <- 0
    d_covr_pred <- (colSums(c(y)>pred) - n_expected)/n_expected
    y_lab <- "Relative difference in exceedences from expected"
    ylims_min <- c(-1,1)
    ylims_max <- c(-1,max(ylim_ratio,1))
  }
  if(type_diff=="ratio"){
    Expected <- 1
    d_covr_pred <- colSums(c(y)>pred) / n_expected
    y_lab <- "Ratio of exceedences to expected"
    ylims_min <- c(0,2)
    ylims_max <- c(0,max(ylim_ratio,2))
  }
  dQ_nm_factors <- c('Predictions', dQ_names)
  
  df <- list()
  for(dQ_name in dQ_names){
    # Conform_pred <- pred + matrix(dQ_list[[dQ_name]], nrow=n, ncol=nb_prob_lvls_predict, byrow=TRUE)
    Conform_pred <- confPred_dQ_Cpred_select(pred, Cpred_list, Cpred_type, dQ_name)
    if(type_diff=="diff"){
      d_covr_dQ <- colSums(c(y)>Conform_pred) - n_expected
    }
    if(type_diff=="reldiff"){
      d_covr_dQ <- (colSums(c(y)>Conform_pred) - n_expected)/n_expected
    }
    if(type_diff=="ratio"){
      d_covr_dQ <- colSums(c(y)>Conform_pred) / n_expected
    }
    df[[dQ_name]] <- data.frame(Quantile=Q_lvl_nm, Pred=d_covr_pred, Conformalized=d_covr_dQ, 
                                predtype=factor(c(dQ_name), levels=dQ_names),
                                Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
    rename_with(~str_replace(., "Pred", met_name)) %>%
    tidyr::gather(key="Type", value="Exceedences", all_of(met_names), factor_key=TRUE)
    
    # Replace df$Finiteness with inf_entries_conf, at df$Type=="Conformalized" and df$Quantile in quantile_lvl_names
    # inf_entries_conf <- factor(ifelse(is.infinite(c(dQ_list[[dQ_name]])), "Infinite", "Finite"), levels=c("Finite", "Infinite"))
    inf_entries_conf <- infinite_pred_entries_factor(Cpred_list, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    names(inf_entries_conf) <- quantile_lvl_names
    df[[dQ_name]][df[[dQ_name]]$Type=="Conformalized","Finiteness"] <- unname(inf_entries_conf[df[[dQ_name]][df[[dQ_name]]$Type=="Conformalized",]$Quantile])
  }
  df <- bind_rows(df)
  
  # met_color <- if(met_name %in% names(my_palette_methods)) my_palette_methods[[met_name]] else my_palette$blue
  met_color <- my_palette$blue
  
  linetypes <- c("dashed","solid")
  names(linetypes) <- met_names
  color_scale <- c(met_color, my_palette$green)
  names(color_scale) <- met_names
  
  logp1_ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000)
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){log(x*100+1)}, inverse=function(x){(exp(x)-1)/100}, domain=c(-0,Inf),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  nex_plt <- df %>% 
    ggplot(aes(x=Quantile, y=Exceedences, group=Type, color=Type, linetype=Type, shape=Finiteness)) +
    geom_hline(yintercept=Expected, linetype="dotted", color="black", linewidth=0.5) +
    geom_line(linewidth=1) + geom_point(size=2) + scale_linetype_manual(values=linetypes) + scale_color_manual(values=color_scale) +
    scale_shape_manual(values=c("Finite"=16, "Infinite"=4), na.value=8) + # 16 1, 13 4
    labs(title=NULL, x="Confidence level", y="Number of exceedences", color=NULL, linetype=NULL, shape=NULL) + theme(legend.position=legend.position) + 
    coord_cartesian(ylim=c(min(max(min(df$Exceedences),ylims_max[1]),ylims_min[1]), max(min(max(df$Exceedences),ylims_max[2]),ylims_min[2]))) + 
    facet_wrap(facets=vars(predtype), ncol=min(length(dQ_names), nb_cols), scales="fixed") + # "fixed" "free_x" + 
    if(factorize){scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))}else{scale_x_continuous(expand=c(0.02,0))} #, guide=guide_axis(angle=45) #, guide=guide_axis(n.dodge=2)
  if(log_scaling){nex_plt <- nex_plt + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))}
  else{nex_plt <- nex_plt + scale_y_continuous(expand=c(0.02,0))}
  return(nex_plt)
}


plot_exceedences_quantile_dQ_comp <- function(pred_eqrn, pred_unc, pred_exqar, pred_gbex, pred_egam,
                                              Cpred_list_eqrn, Cpred_list_unc, Cpred_list_exqar, Cpred_list_gbex, Cpred_list_egam,
                                              Cpred_type=c('dQ','Cpred'),
                                              dQ_names=c('dQ_Empirical','dQ_GPD_profile_naive','dQ_GPD_profile',
                                                         'dQ_GPD_boot','dQ_GPD_delta','dQ_GPD_max','dQ_GPD_simple'),
                                              y, quantile_levels, quantile_lvl_names=NULL, prop_inf_thresh=0.5,
                                              log_scaling=FALSE, factorize=TRUE, nb_cols=3, legend.position="bottom"){
  
  Cpred_type <- match.arg(Cpred_type)
  n <- nrow(pred_eqrn)
  nb_prob_lvls_predict <- length(quantile_levels)
  if(n!=length(y)){stop("Observation number mismatch between predictions and y in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=ncol(pred_eqrn)){stop("Quantile levels mismatch between predictions and quantile_levels in 'plot_exceedences_quantile'.")}
  
  met_names_transl <- c('dQ_'='', '_'=' ', 'Empirical'='Classical', #'Pred'='Prediction', 
                        'GPD norm'='GPD delta', 'GPD multi'='GPD max')
  
  if(is.null(quantile_lvl_names)){
    Q_lvls <- if(factorize){as_factor(roundm(quantile_levels,4))}else{quantile_levels}
  }else {
    if(nb_prob_lvls_predict!=length(quantile_lvl_names)){
      stop("Quantile levels mismatch between quantile_levels and quantile_lvl_names in 'plot_exceedences_quantile_dQ_comp'.")
    }
    Q_lvls <- quantile_lvl_names
  }
  
  met_names <- c("Expected", "Uncond", "EXQAR", "EGAM", "GBEX", "EQRN")
  
  dQ_nm_factors <- c('Predictions', dQ_names)
  
  df <- data.frame(Quantile=Q_lvls, Expected=(1-quantile_levels)*n, 
                   Uncond=colSums(c(y)>pred_unc), 
                   EXQAR=colSums(c(y)>pred_exqar), EGAM=colSums(c(y)>pred_egam), GBEX=colSums(c(y)>pred_gbex), EQRN=colSums(c(y)>pred_eqrn),
                   predtype=factor(c('Predictions'), levels=dQ_nm_factors),
                   Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
    tidyr::gather(key="Method", value="Exceedences", all_of(met_names), factor_key=TRUE)
  for(dQ_name in dQ_names){
    # Conform_eqrn <- pred_eqrn + matrix(dQ_list_eqrn[[dQ_name]], nrow=n, ncol=nb_prob_lvls_predict, byrow=TRUE)
    Conform_eqrn <- confPred_dQ_Cpred_select(pred_eqrn, Cpred_list_eqrn, Cpred_type, dQ_name)
    Conform_unc <- confPred_dQ_Cpred_select(pred_unc, Cpred_list_unc, Cpred_type, dQ_name)
    Conform_exqar <- confPred_dQ_Cpred_select(pred_exqar, Cpred_list_exqar, Cpred_type, dQ_name)
    Conform_gbex <- confPred_dQ_Cpred_select(pred_gbex, Cpred_list_gbex, Cpred_type, dQ_name)
    Conform_egam <- confPred_dQ_Cpred_select(pred_egam, Cpred_list_egam, Cpred_type, dQ_name)
    dfQ <- data.frame(Quantile=Q_lvls, Expected=(1-quantile_levels)*n,
                    Uncond=colSums(c(y)>Conform_unc), 
                    EXQAR=colSums(c(y)>Conform_exqar), EGAM=colSums(c(y)>Conform_gbex), GBEX=colSums(c(y)>Conform_egam), EQRN=colSums(c(y)>Conform_eqrn), 
                    predtype=factor(c(dQ_name), levels=dQ_nm_factors),
                    Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
      tidyr::gather(key="Method", value="Exceedences", all_of(met_names), factor_key=TRUE)
    
    # Replace df$Finiteness with inf_entries_conf, at df$Method and df$Quantile in quantile_lvl_names
    # inf_entries_eqrn <- factor(ifelse(is.infinite(c(dQ_list_eqrn[[dQ_name]])), "Infinite", "Finite"), levels=c("Finite", "Infinite"))
    inf_entries_eqrn <- infinite_pred_entries_factor(Cpred_list_eqrn, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_unc <- infinite_pred_entries_factor(Cpred_list_unc, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_exqar <- infinite_pred_entries_factor(Cpred_list_exqar, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_gbex <- infinite_pred_entries_factor(Cpred_list_gbex, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_egam <- infinite_pred_entries_factor(Cpred_list_egam, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    names(inf_entries_eqrn) <- Q_lvls
    names(inf_entries_unc) <- Q_lvls
    names(inf_entries_exqar) <- Q_lvls
    names(inf_entries_gbex) <- Q_lvls
    names(inf_entries_egam) <- Q_lvls
    dfQ[dfQ$Method=="EQRN","Finiteness"] <- unname(inf_entries_eqrn[dfQ[dfQ$Method=="EQRN",]$Quantile])
    dfQ[dfQ$Method=="Uncond","Finiteness"] <- unname(inf_entries_unc[dfQ[dfQ$Method=="Uncond",]$Quantile])
    dfQ[dfQ$Method=="EXQAR","Finiteness"] <- unname(inf_entries_exqar[dfQ[dfQ$Method=="EXQAR",]$Quantile])
    dfQ[dfQ$Method=="GBEX","Finiteness"] <- unname(inf_entries_gbex[dfQ[dfQ$Method=="GBEX",]$Quantile])
    dfQ[dfQ$Method=="EGAM","Finiteness"] <- unname(inf_entries_egam[dfQ[dfQ$Method=="EGAM",]$Quantile])
    
    df <- bind_rows(df, dfQ)
  }
  
  linetypes <- c("solid","dotted","dotdash","longdash","twodash","solid")
  names(linetypes) <- met_names
  color_scale <- my_palette_methods[c("Uncond", "EXQAR", "EGAM", "GBEX", "EQRN")]
  color_scale <- c("Expected"="black",color_scale)
  
  logp1_ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000)
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){log(x*100+1)}, inverse=function(x){(exp(x)-1)/100}, domain=c(-0,Inf),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  nex_plt <- df %>% 
    mutate(predtype=factor(stringr::str_replace_all(predtype, met_names_transl),
                           levels=stringr::str_replace_all(dQ_nm_factors, met_names_transl))) %>% 
    ggplot( aes(x=Quantile, y=Exceedences, group=Method, color=Method, linetype=Method, shape=Finiteness)) +
    geom_line(linewidth=1) + geom_point(size=2) + scale_linetype_manual(values=linetypes) + scale_color_manual(values=color_scale) +
    scale_shape_manual(values=c("Finite"=16, "Infinite"=4), na.value=8) + # 16 1, 13 4
    labs(title=NULL, x="Confidence level", y="Number of exceedences", color=NULL, linetype=NULL, shape=NULL) + theme(legend.position=legend.position) +
    facet_wrap(facets=vars(predtype), ncol=min(length(dQ_names)+1, nb_cols), scales="fixed") + # "fixed" "free_x" + 
    # facet_grid(cols=vars(predtype), scales="fixed") + # "fixed" "free_x" + 
    if(factorize){scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))}else{scale_x_continuous(expand=c(0.02,0))} #, guide=guide_axis(angle=45) #, guide=guide_axis(n.dodge=2)
  if(log_scaling){nex_plt <- nex_plt + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))}
  else{nex_plt <- nex_plt + scale_y_continuous(expand=c(0.02,0))}
  return(nex_plt)
}

plot_exceedences_quantile_dQ_comp_diff <- function(pred_eqrn, pred_unc, pred_exqar, pred_gbex, pred_egam,
                                              Cpred_list_eqrn, Cpred_list_unc, Cpred_list_exqar, Cpred_list_gbex, Cpred_list_egam,
                                              Cpred_type=c('dQ','Cpred'),
                                              dQ_names=c('dQ_Empirical','dQ_GPD_profile_naive','dQ_GPD_profile',
                                                         'dQ_GPD_boot','dQ_GPD_delta','dQ_GPD_max','dQ_GPD_simple'),
                                              y, quantile_levels, quantile_lvl_names=NULL, prop_inf_thresh=0.5,
                                              type_diff=c("diff", "reldiff", "ratio"), ylim_ratio=20,
                                              log_scaling=FALSE, factorize=TRUE, nb_cols=3, legend.position="bottom"){
  
  Cpred_type <- match.arg(Cpred_type)
  type_diff <- match.arg(type_diff)
  n <- nrow(pred_eqrn)
  nb_prob_lvls_predict <- length(quantile_levels)
  if(n!=length(y)){stop("Observation number mismatch between predictions and y in 'plot_exceedences_quantile'.")}
  if(nb_prob_lvls_predict!=ncol(pred_eqrn)){stop("Quantile levels mismatch between predictions and quantile_levels in 'plot_exceedences_quantile'.")}
  
  met_names_transl <- c('dQ_'='', '_'=' ', 'Empirical'='Classical', #'Pred'='Prediction',  
                        'GPD norm'='GPD delta', 'GPD multi'='GPD max')
  
  if(is.null(quantile_lvl_names)){
    Q_lvls <- if(factorize){as_factor(roundm(quantile_levels,4))}else{quantile_levels}
  }else {
    if(nb_prob_lvls_predict!=length(quantile_lvl_names)){
      stop("Quantile levels mismatch between quantile_levels and quantile_lvl_names in 'plot_exceedences_quantile_dQ_comp'.")
    }
    Q_lvls <- quantile_lvl_names
  }
  
  met_names <- c("Uncond", "EXQAR", "EGAM", "GBEX", "EQRN")
  
  n_expected <- (1-quantile_levels)*n
  if(type_diff=="diff"){
    Expected <- 0
    d_Uncond <- colSums(c(y)>pred_unc) - n_expected
    d_EXQAR <- colSums(c(y)>pred_exqar) - n_expected
    d_EGAM <- colSums(c(y)>pred_egam) - n_expected
    d_GBEX <- colSums(c(y)>pred_gbex) - n_expected
    d_EQRN <- colSums(c(y)>pred_eqrn) - n_expected
    y_lab <- "Difference in exceedences from expected"
    ylims_min <- c(-10,10)
    ylims_max <- c(-max(ylim_ratio*max(n_expected),10), max(ylim_ratio*max(n_expected),10))
  }
  if(type_diff=="reldiff"){
    Expected <- 0
    d_Uncond <- (colSums(c(y)>pred_unc) - n_expected)/n_expected
    d_EXQAR <- (colSums(c(y)>pred_exqar) - n_expected)/n_expected
    d_EGAM <- (colSums(c(y)>pred_egam) - n_expected)/n_expected
    d_GBEX <- (colSums(c(y)>pred_gbex) - n_expected)/n_expected
    d_EQRN <- (colSums(c(y)>pred_eqrn) - n_expected)/n_expected
    y_lab <- "Relative difference in exceedences from expected"
    ylims_min <- c(-1,1)
    ylims_max <- c(-1,max(ylim_ratio,1))
  }
  if(type_diff=="ratio"){
    Expected <- 1
    d_Uncond <- colSums(c(y)>pred_unc) / n_expected
    d_EXQAR <- colSums(c(y)>pred_exqar) / n_expected
    d_EGAM <- colSums(c(y)>pred_egam) / n_expected
    d_GBEX <- colSums(c(y)>pred_gbex) / n_expected
    d_EQRN <- colSums(c(y)>pred_eqrn) / n_expected
    y_lab <- "Ratio of exceedences to expected"
    ylims_min <- c(0,2)
    ylims_max <- c(0,max(ylim_ratio,2))
  }
  dQ_nm_factors <- c('Predictions', dQ_names)
  
  df <- data.frame(Quantile=Q_lvls, Uncond=d_Uncond,
                   EXQAR=d_EXQAR, EGAM=d_EGAM, GBEX=d_GBEX, EQRN=d_EQRN, 
                   predtype=factor(c('Predictions'), levels=dQ_nm_factors),
                   Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
    tidyr::gather(key="Method", value="Exceedences", all_of(met_names), factor_key=TRUE)
  for(dQ_name in dQ_names){
    # Conform_eqrn <- pred_eqrn + matrix(dQ_list_eqrn[[dQ_name]], nrow=n, ncol=nb_prob_lvls_predict, byrow=TRUE)
    Conform_eqrn <- confPred_dQ_Cpred_select(pred_eqrn, Cpred_list_eqrn, Cpred_type, dQ_name) 
    Conform_unc <- confPred_dQ_Cpred_select(pred_unc, Cpred_list_unc, Cpred_type, dQ_name)
    Conform_exqar <- confPred_dQ_Cpred_select(pred_exqar, Cpred_list_exqar, Cpred_type, dQ_name)
    Conform_gbex <- confPred_dQ_Cpred_select(pred_gbex, Cpred_list_gbex, Cpred_type, dQ_name)
    Conform_egam <- confPred_dQ_Cpred_select(pred_egam, Cpred_list_egam, Cpred_type, dQ_name)
    if(type_diff=="diff"){
      ddQ_Uncond <- colSums(c(y)>Conform_unc) - n_expected
      ddQ_EXQAR <- colSums(c(y)>Conform_exqar) - n_expected
      ddQ_EGAM <- colSums(c(y)>Conform_egam) - n_expected
      ddQ_GBEX <- colSums(c(y)>Conform_gbex) - n_expected
      ddQ_EQRN <- colSums(c(y)>Conform_eqrn) - n_expected
    }
    if(type_diff=="reldiff"){
      ddQ_Uncond <- (colSums(c(y)>Conform_unc) - n_expected)/n_expected
      ddQ_EXQAR <- (colSums(c(y)>Conform_exqar) - n_expected)/n_expected
      ddQ_EGAM <- (colSums(c(y)>Conform_egam) - n_expected)/n_expected
      ddQ_GBEX <- (colSums(c(y)>Conform_gbex) - n_expected)/n_expected
      ddQ_EQRN <- (colSums(c(y)>Conform_eqrn) - n_expected)/n_expected
    }
    if(type_diff=="ratio"){
      ddQ_Uncond <- colSums(c(y)>Conform_unc) / n_expected
      ddQ_EXQAR <- colSums(c(y)>Conform_exqar) / n_expected
      ddQ_EGAM <- colSums(c(y)>Conform_egam) / n_expected
      ddQ_GBEX <- colSums(c(y)>Conform_gbex) / n_expected
      ddQ_EQRN <- colSums(c(y)>Conform_eqrn) / n_expected
    }
    dfQ <- data.frame(Quantile=Q_lvls, Uncond=ddQ_Uncond,
                      EXQAR=ddQ_EXQAR, EGAM=ddQ_EGAM, GBEX=ddQ_GBEX, EQRN=ddQ_EQRN, 
                      predtype=factor(c(dQ_name), levels=dQ_nm_factors),
                      Finiteness=factor(rep("Finite",nb_prob_lvls_predict), levels=c("Finite", "Infinite"))) %>%
      tidyr::gather(key="Method", value="Exceedences", all_of(met_names), factor_key=TRUE)
    
    # Replace df$Finiteness with inf_entries_conf, at df$Method and df$Quantile in Q_lvls
    # inf_entries_eqrn <- factor(ifelse(is.infinite(c(dQ_list_eqrn[[dQ_name]])), "Infinite", "Finite"), levels=c("Finite", "Infinite"))
    inf_entries_eqrn <- infinite_pred_entries_factor(Cpred_list_eqrn, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_unc <- infinite_pred_entries_factor(Cpred_list_unc, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_exqar <- infinite_pred_entries_factor(Cpred_list_exqar, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_gbex <- infinite_pred_entries_factor(Cpred_list_gbex, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    inf_entries_egam <- infinite_pred_entries_factor(Cpred_list_egam, Cpred_type, dQ_name, prop_inf_thresh=prop_inf_thresh)
    names(inf_entries_eqrn) <- Q_lvls
    names(inf_entries_unc) <- Q_lvls
    names(inf_entries_exqar) <- Q_lvls
    names(inf_entries_gbex) <- Q_lvls
    names(inf_entries_egam) <- Q_lvls
    dfQ[dfQ$Method=="EQRN","Finiteness"] <- unname(inf_entries_eqrn[dfQ[dfQ$Method=="EQRN",]$Quantile])
    dfQ[dfQ$Method=="Uncond","Finiteness"] <- unname(inf_entries_unc[dfQ[dfQ$Method=="Uncond",]$Quantile])
    dfQ[dfQ$Method=="EXQAR","Finiteness"] <- unname(inf_entries_exqar[dfQ[dfQ$Method=="EXQAR",]$Quantile])
    dfQ[dfQ$Method=="GBEX","Finiteness"] <- unname(inf_entries_gbex[dfQ[dfQ$Method=="GBEX",]$Quantile])
    dfQ[dfQ$Method=="EGAM","Finiteness"] <- unname(inf_entries_egam[dfQ[dfQ$Method=="EGAM",]$Quantile])
    
    df <- bind_rows(df, dfQ)
  }
  
  
  linetypes <- c("dotted","dotdash","longdash","twodash","solid")
  names(linetypes) <- met_names
  color_scale <- my_palette_methods[c("Uncond", "EXQAR", "EGAM", "GBEX", "EQRN")]
  
  logp1_ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000)
  trans_logp1 <- scales::trans_new(name="logp1", transform=function(x){log(x*100+1)}, inverse=function(x){(exp(x)-1)/100}, domain=c(-0,Inf),
                                   breaks=function(a)logp1_ticks, format=scales::number_format(accuracy=0.1))
  
  nex_plt <- df %>% 
    mutate(predtype=factor(stringr::str_replace_all(predtype, met_names_transl),
                           levels=stringr::str_replace_all(dQ_nm_factors, met_names_transl))) %>% 
    ggplot( aes(x=Quantile, y=Exceedences, group=Method, color=Method, linetype=Method, shape=Finiteness)) +
    geom_hline(yintercept=Expected, linetype="dotted", color="black", linewidth=0.5) +
    geom_line(linewidth=1) + geom_point(size=2) + scale_linetype_manual(values=linetypes) + scale_color_manual(values=color_scale) +
    scale_shape_manual(values=c("Finite"=16, "Infinite"=4), na.value=8) + # 16 1, 13 4
    labs(title=NULL, x="Confidence level", y=y_lab, color=NULL, linetype=NULL, shape=NULL) + theme(legend.position=legend.position) + 
    coord_cartesian(ylim=c(min(max(min(df$Exceedences),ylims_max[1]),ylims_min[1]), max(min(max(df$Exceedences),ylims_max[2]),ylims_min[2]))) + 
    facet_wrap(facets=vars(predtype), ncol=min(length(dQ_names)+1, nb_cols), scales="fixed") + # "fixed" "free_x" + 
    # facet_grid(cols=vars(predtype), scales="fixed") + # "fixed" "free_x" + 
    if(factorize){scale_x_discrete(expand=c(0.02,0), guide=guide_axis(angle=45))}else{scale_x_continuous(expand=c(0.02,0))} #, guide=guide_axis(angle=45) #, guide=guide_axis(n.dodge=2)
  if(log_scaling){nex_plt <- nex_plt + scale_y_continuous(trans=trans_logp1, labels=logp1_ticks, expand=c(0.02,0))}
  else{nex_plt <- nex_plt + scale_y_continuous(expand=c(0.02,0))}
  return(nex_plt)
}





