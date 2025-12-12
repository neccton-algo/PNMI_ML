#
# Useful functions for xgboost
#
# (c) 2020 L Drago, T Panaïotis, J-O Irisson, GNU General Public License v3


#' xgboost with sensible defaults
#'
#' @inheritParams xgboost::xgboost
xgb <- function(data, label, nrounds=150, subsample=0.8, nthread=6, verbose=0, print_every_n=10, ...) {
  require("xgboost")
  out <- xgboost::xgboost(data=data, label=label,
                          nrounds=nrounds, subsample=subsample,
                          nthread=nthread, verbose=verbose, print_every_n=print_every_n, ...
  )
  return(out)
}


#' Repeated xgboost fitting (to reduce variability)
#'
#' @inheritParams xgboost::xgboost
#' @param repet number of repetitions
xgb_r <- function(repet=10, ...) {
  out <- lapply(1:repet, function(i) { xgb(...) })
  class(out) <- c("xgbr", class(out))
  return(out)
}


#' Predict from a repeated fitting and reduce repetitions
#'
#' @inheritParams predict.xgb.Booster
#' @param fun function to reduce values across repetitions
#' @param variance whether to predict the variance among repetitions in addition to the median/mean. The variance measure is adapted to which summary function is used
#'
#' @return A vector of predicted values when variance is FALSE, the default; a data.frame with predicted values and a measure of varibility around the predicted values among repreated fits.
predict.xgbr <- function(object, newdata, fun=c("median", "mean"), variance=FALSE, ...) {
  fun <- match.arg(fun)
  # predict for each repetition
  pred <- sapply(object, function(o) {predict(o, newdata=newdata, ...)})
  # this produces a matrix with as many columns as repetitions
  # compute stats accross repetitions
  if (fun == "median") {
    out <- apply(pred, 1, median)
    if (variance) {
      out <- data.frame(pred=out, pred_variab=apply(pred, 1, mad))
    }
  } else {
    out <- apply(pred, 1, mean)
    if (variance) {
      out <- data.frame(pred=out, pred_variab=apply(pred, 1, sd))
    }
  }
  return(out)
}

#' Importance of features in a model
#'
#' @param models list of models from xgbr
xgbr.importance <- function(models) {
  require("xgboost")
  require("dplyr")
  feat <- models[[1]]$feature_names
  d <- lapply(models, function(m) { xgb.importance(feat, m) }) %>%
    bind_rows() %>%
    group_by(Feature) %>%
    summarise_all(.funs=list(mean=mean, sd=sd)) %>%
    ungroup() %>%
    arrange(desc(Gain_mean)) %>%
    mutate(Feature=factor(Feature, levels=Feature))
  class(d) <- c("xgbr.importance", class(d))
  return(d)
}


#' xgboost cross validation with sensible defaults
#'
#' @inheritParams xgboost::xgb.cv
#'
#' @return only return the `evaluation_log` with easier (but less expressive) default names
xgb_cv <- function(params, data, label, nfold=4, nrounds=150, subsample=0.8, nthread=6, verbose=0, print_every_n=10, ...) {
  require("xgboost")
  require("dplyr")
  # If params is provided, merge it with other arguments
  if (!is.null(params)) {
    args <- c(list(data=data, label=label, nfold=nfold, nrounds=nrounds,
                   subsample=subsample, nthread=nthread, verbose=verbose,
                   print_every_n=print_every_n), params, list(...))
    res <- do.call(xgboost::xgb.cv, args)
  } else {
    res <- xgboost::xgb.cv(data=data, label=label, nfold=nfold,
                           nrounds=nrounds, subsample=subsample,
                           nthread=nthread, verbose=verbose, print_every_n=print_every_n, ...
    )
  }
  out <- bind_rows(
    select(res$evaluation_log, iter, contains("train")) %>% set_names(c("trees", "error", "std")) %>% mutate(set="train"),
    select(res$evaluation_log, iter, contains("test"))  %>% set_names(c("trees", "error", "std")) %>% mutate(set="valid")
  )
  class(out) <- c("xgb.cv.eval", class(out))
  return(out)
}

#' Repeated cross-validation for xgboost
#'
#' @param repet number of repetitions
#' @inheritParams xgb_cv
xgb_rcv <- function(repet=5, ...) {
  require("dplyr")
  # repeat the cross validation `repet` times
  res <- lapply(1:repet, function(r, ...) {
    xgb_cv(...)
  }, ...)
  # combine the results in a single data.frame
  res <- bind_rows(res)
  # and compute the average
  out <- res %>% group_by(set, trees) %>% summarise(rstd=sd(error), error=mean(error), std=mean(std)) %>% ungroup()
  class(out) <- c("xgb.rcv.eval", class(out))
  return(out)
}

#' Grid search with repeated cross validation
#'
#' @inheritParams xgboost::xgb.cv
#' @param params_grid
#xgb_grid <- function(params_grid, ...) {
#  require("dplyr")
#  out <- params_grid %>% rowwise() %>% do({
#    #res <- xgb_rcv(params=., ...)
#    res <- xgb_rcv(params=as.list(.), ...)
#    bind_cols(res, as.data.frame(.)[rep(1, nrow(res)),])
#  }) %>% ungroup()
#  # turn the hyperparameters into factors
#  hyperp <- names(params_grid)
#  for (p in hyperp) {out[[p]] <- factor(out[[p]])}
#  class(out) <- c("xgb.grid.eval", class(out))
#  return(out)
#}
xgb_grid <- function(params_grid, data, label, repet=5, nfold=4, nrounds=150, subsample=0.8, nthread=6, verbose=0, print_every_n=10, ...) {
  require("dplyr")
  require("xgboost")

  # Process each row of the grid
  results_list <- list()

  for(i in 1:nrow(params_grid)) {
    cat("Testing hyperparameters:", i, "of", nrow(params_grid), "\n")

    # Get current hyperparameter combination
    current_params <- as.list(params_grid[i, ])

    # Repeat cross-validation multiple times for this parameter combination
    cv_results <- list()

    for(rep in 1:repet) {
      # Prepare arguments for xgb.cv
      cv_args <- c(
        list(
          data = data,
          label = label,
          nfold = nfold,
          nrounds = nrounds,
          subsample = subsample,
          nthread = nthread,
          verbose = verbose,
          print_every_n = print_every_n
        ),
        current_params,  # Add hyperparameters
        list(...)        # Add any additional arguments
      )

      # Run cross-validation
      cv_result <- do.call(xgboost::xgb.cv, cv_args)

      # Extract results and format
      cv_formatted <- bind_rows(
        select(cv_result$evaluation_log, iter, contains("train")) %>%
          set_names(c("trees", "error", "std")) %>%
          mutate(set="train"),
        select(cv_result$evaluation_log, iter, contains("test")) %>%
          set_names(c("trees", "error", "std")) %>%
          mutate(set="valid")
      )

      cv_results[[rep]] <- cv_formatted
    }

    # Combine results across repetitions
    combined_cv <- bind_rows(cv_results)

    # Compute average across repetitions
    avg_cv <- combined_cv %>%
      group_by(set, trees) %>%
      summarise(
        rstd = sd(error),
        error = mean(error),
        std = mean(std),
        .groups = 'drop'
      )

    # Add hyperparameters to results
    # Convert current_params to a data frame and replicate for each row
    params_df <- as.data.frame(current_params)[rep(1, nrow(avg_cv)), , drop = FALSE]
    avg_cv_with_params <- bind_cols(avg_cv, params_df)

    results_list[[i]] <- avg_cv_with_params
  }

  # Combine all results
  out <- bind_rows(results_list)

  # Turn hyperparameters into factors
  hyperp <- names(params_grid)
  for (p in hyperp) {
    out[[p]] <- factor(out[[p]])
  }

  class(out) <- c("xgb.grid.eval", class(out))
  return(out)
}

#' Plot evaluation statistic afet xgboost modelling
#'
#' @param x result of xgb_cv
plot.xgb.cv.eval <- function(x, std=TRUE) {
  require("ggplot2")
  p <- ggplot(x)
  if (std) {
    p <- p + geom_ribbon(aes(trees, ymin=error-std, ymax=error+std, fill=set), alpha=0.3)
  }
  p <- p + geom_path(aes(trees, error, colour=set))
  return(p)
}
#' @param x result of xgb_rcv
plot.xgb.rcv.eval <- function(x, std=FALSE, rstd=TRUE) {
  require("ggplot2")
  p <- ggplot(x)
  if (std) {
    p <- p + geom_ribbon(aes(trees, ymin=error-std, ymax=error+std, fill=set), alpha=0.1)
  }
  if (rstd) {
    p <- p + geom_ribbon(aes(trees, ymin=error-rstd, ymax=error+rstd, fill=set), alpha=0.3)
  }
  p <- p + geom_path(aes(trees, error, colour=set))
  return(p)
}
#' @param x result of xgb_grid
plot.xgb.grid.eval <- function(x, set="valid", std=FALSE, rstd=FALSE) {
  require("dplyr")
  require("ggplot2")
  # NB: works only with eta, min_child_weight, max_depth as hyperparameters
  x <- filter(x, set==!!set)
  p <- ggplot(x) + facet_grid(eta~min_child_weight)
  if (std) {
    p <- p + geom_ribbon(aes(trees, ymin=error-std, ymax=error+std, fill=max_depth), alpha=0.1)
  }
  if (rstd) {
    p <- p + geom_ribbon(aes(trees, ymin=error-rstd, ymax=error+rstd, fill=max_depth), alpha=0.3)
  }
  p <- p + geom_path(aes(trees, error, colour=max_depth))
  return(p)
}


#' Plot feature importance as a bar graph
#'
#' @param d table output from xgbr.importance
plot.xgbr.importance <- function(d) {
  require("ggplot2")
  # reverse order for plot
  d$Feature <- factor(d$Feature, levels=rev(levels(d$Feature)))
  # plot
  ggplot(d) +
    geom_col(aes(y=Gain_mean, x=Feature)) +
    geom_errorbar(aes(x=Feature, ymin=Gain_mean - Gain_sd, ymax=Gain_mean + Gain_sd), width=0.25) +
    coord_flip() + labs(y="Gain")
}


#' Plot predicted vs true
#'
#' @param d data.frame with columns biomass (true) and pred (predicted)
pred_plot <- function(d, index, pred_col = "pred") {
  library("ggplot2")
  ggplot(d) + coord_fixed() + facet_wrap(~set) +
    # 1:1 line
    geom_abline(intercept=0, slope=1, colour="#3B87B3") +
    # data points
    geom_point(aes(x = .data[[index]], y = .data[[pred_col]]),
               size=0.5, alpha=0.5) +
    # nicer aspect
    scale_x_continuous(trans="log1p") + scale_y_continuous(trans="log1p") +
    labs(x=paste0("True ", index), y=paste0("Predicted ", index))
}

#' Give performance report of a prediction
#'
#' @param d data.frame with columns biomass (true) and pred (predicted)
pred_report <- function(d, index) {
  require("dplyr")
  require("MLmetrics")
  report <- d %>% group_by(set) %>% do({
    data.frame(
      RMSE=RMSE(.$pred, .[[index]]),
      MAE=MAE(.$pred, .[[index]]),
      R2=R2_Score(.$pred, .[[index]]) * 100,
      R2_correl=cor(.$pred, .[[index]])^2 * 100,
      R2_correl_log=cor(log1p(.$pred), log1p(.[[index]]))^2 * 100
    )
  }) %>%
    ungroup() %>%
    as.data.frame() # easier to print
  # print it nicely
  print(report, digits=3)
  # return is without displaying it further
  return(invisible(report))
}

#' Plot partial dependence plots for an xgbr object
#'
#' @param models object from xgb_r
#' @param train training matrix
#' @param n number of variables to plot (in deacreasing order of importance)
#' @param grid.resolution
partials <- function(models, train, n=NULL, grid.resolution=50, quant.resolution=20, mult=1, regression =TRUE) {
  require("pdp")

  # get explanatory variables and their importance
  imp <- xgbr.importance(models)
  vars <- levels(imp$Feature)
  # NB: ordered in *increasing* order of importance

  # select the n first
  n <- min(length(vars), n)
  vars <- vars[1:n]

  if (regression == FALSE) {
    # Custom predict function to extract P(High) only
    pred_wrapper <- function(object, newdata) {
      preds <- predict(object, newdata)
      if(length(preds) == 2 * nrow(newdata)) {
        pred_matrix <- matrix(preds, ncol=2, byrow=TRUE)
        return(pred_matrix[, 2])  # Column 2 = P(High)
      }
      return(preds)
    }

    d <- map_dfr(vars, function(v) {
      p <- map_dfr(models, function(m) {
        p <- partial(m, pred.var=v, train=train,
                     pred.fun=pred_wrapper,  # ADD THIS LINE
                     plot=FALSE, grid.resolution=grid.resolution)
        p <- data.frame(p)
        names(p)[1] <- "val"
        return(p)
      }, .id="id")
      p %>% group_by(val) %>% summarise(yhat_m=mean(yhat), yhat_sd=sd(yhat))
    }, .id="var")

  } else {
  # compute the partial dependence plot for each feature and each model
  d <- map_dfr(vars, function(v) {
    p <- map_dfr(models, function(m) {
      p <- partial(m, pred.var=v, train=train, type="regression", plot=FALSE, grid.resolution=grid.resolution)
      p <- data.frame(p)
      names(p)[1] <- "val"
      return(p)
    }, .id="id")
    # summarise accross model runs
    p %>% group_by(val) %>% summarise(yhat_m=mean(yhat), yhat_sd=sd(yhat))
  }, .id="var")

  }
  d$var <- vars[as.numeric(d$var)]

  # prepare facet labels
  imp <- mutate(imp,
                Feature=as.character(Feature),
                label=str_c(Feature, " (", round(Gain_mean*100), "±", round(Gain_sd*100), "%)"),
                label=factor(label, levels=label)
  )
  d <- left_join(d, select(imp, var=Feature, label), by="var")

  # rescale y
  d <- mutate(d,
    yhat_m  = yhat_m  / mult,
    yhat_sd = yhat_sd / mult
  )

  # compute percentiles of the training data
  quants <- train[,vars] %>% data.frame() %>%
    lapply(quantile, probs=seq(0,1,length.out=quant.resolution+1), na.rm=TRUE) %>%
    bind_cols() %>%
    gather(key="var", val="val") %>%
    left_join(select(imp, var=Feature, label), by="var")

  # and plot the result
  ggplot(d) +
    geom_rug(aes(x=val), data=quants, alpha=0.75) +
    geom_ribbon(aes(x=val, ymin=yhat_m-yhat_sd, ymax=yhat_m+yhat_sd), alpha=0.25) +
    geom_path(aes(x=val, y=yhat_m)) +
    facet_wrap(~label, scales="free_x") +
    labs(y = if(regression) "Predicted" else "Predicted P(High)") +
    {if(!regression) ylim(0, 1)} +
    theme(axis.title.x=element_blank())
}
