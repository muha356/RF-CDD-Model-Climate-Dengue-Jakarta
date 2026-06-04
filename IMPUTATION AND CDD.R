library(openxlsx)
library(dplyr)
library(ggplot2)
library(reshape2)

regions <- list(
  jakbar = "D:/Tugas Galih SMT 6/Bismillah BRIN/Data/Jakbar_R1.xlsx",
  jakpus = "D:/Tugas Galih SMT 6/Bismillah BRIN/Data/Jakpus_R1.xlsx",
  jaksel = "D:/Tugas Galih SMT 6/Bismillah BRIN/Data/Jaksel_R1.xlsx",
  jaktim = "D:/Tugas Galih SMT 6/Bismillah BRIN/Data/Jaktim_R1.xlsx",
  jakut  = "D:/Tugas Galih SMT 6/Bismillah BRIN/Data/Jakut_R1.xlsx"
)

max_lag <- 16
Y_index <- 2

process_region <- function(file_path, region_name, Y_index, max_lag, method = "spearman") {
  data <- read.xlsx(file_path)
  data <- data[, c(1, 10, 3, 4, 5, 6, 9)]
  
  lag_correlation <- function(x, y, max_lag, method) {
    sapply(0:max_lag, function(lag) {
      if (lag == 0) return(cor(x, y, method = method))
      else return(cor(head(x, -lag), tail(y, -lag), method = method))
    })
  }
  
  d <- dim(data); n <- Y_index
  M <- matrix(0, nrow = max_lag + 1, ncol = d[n] - n,
              dimnames = list(paste0("Lag_", 0:max_lag), colnames(data)[-c(1, Y_index)]))
  
  for (j in 1:(d[n] - n)) {
    M[, j] <- lag_correlation(data[, j + n], data[, Y_index], max_lag, method)
  }
  
  abs_corr <- as.data.frame(abs(M))
  abs_corr$Lag <- 0:max_lag
  
  df <- melt(abs_corr, id.vars = "Lag", variable.name = "Variable", value.name = "Correlation")
  
  best_lags <- sapply(abs_corr[, -ncol(abs_corr)], function(x) which.max(x) - 1)
  
  shift_data <- function(x, lag) {
    if (lag == 0) return(x)
    else return(c(tail(x, -lag), rep(NA, lag)))
  }
  
  for (i in seq_along(best_lags)) {
    new_col <- paste0(names(best_lags)[i], "_lagged")
    data[[new_col]] <- shift_data(data[[names(best_lags)[i]]], best_lags[i])
  }
  
  return(list(
    region = region_name,
    raw_data = data,
    abs_corr = abs_corr,
    df_plot = df,
    best_lags = best_lags,
    data_shifted = data[, c(1, 2, grep("_lagged$", names(data)))]
  ))
}

results <- list()

for (name in names(regions)) {
  results[[name]] <- process_region(
    file_path = regions[[name]],
    region_name = name,
    Y_index = Y_index,
    max_lag = max_lag,
    method = "spearman"
  )
}

for (name in names(results)) {
  p <- ggplot(results[[name]]$df_plot, aes(x = Lag, y = Correlation, color = Variable, group = Variable)) +
    geom_line() + geom_point() +
    labs(title = paste(name, "- Correlation vs Lag"), x = "Lag", y = "Correlation") +
    theme_minimal() + theme(legend.position = "none")
  print(p)
}

best_lags_all <- do.call(rbind, lapply(names(results), function(n) {
  data.frame(Region = n, Variable = names(results[[n]]$best_lags), Best_Lag = results[[n]]$best_lags)
}))
write.csv(best_lags_all, "best_lags_all_regions.csv", row.names = FALSE)



library(dplyr)
library(gcmr)

Empiric.df<-function(data,x) {
  data<-sort(data)
  if(min(data)>0) 
    a<-0 
  else a<-floor(min(data)/100)*100
  if(max(data)<0) 
    b<-0 
  else b<-ceiling(max(data)/100)*100
  for(j in 1:length(x)) {
    if(x[j]<a) 
      x[j]<-a
    if(x[j]>b) 
      x[j]<-b
  }
  data<-c(a,data,b)
  n<-length(data)
  p<-c(rep(0,(n-1)))
  q<-c(rep(0,(n-1)))
  for(i in 2:(n-2)) {
    p[i]<-(data[i]+data[i+1])/2
    q[i]<-(i-1)/(n-2)
  }
  p[1]<-a
  p[n-1]<-b
  q[1]<-0
  q[n-1]<-1
  approx(p,q,xout=c(x))$y
}

process_region_pair <- function(lag_matriks_obj, region_pair_name, 
                                data_x, data_y, col_x, col_y,
                                lag_count = 8, min_noise = -0.015, max_noise = 0.053) {
  
  results <- list()
  
  data_lag_0 <- data.frame(
    u = lag_matriks_obj[[paste0("lag_x_to_y 0)]][, 1],
    v = lag_matriks_obj[[paste0("lag_x_to_y 0)]][, 2]
  )
  
  set.seed(123)
  data_lag_0 <- data_lag_0 + runif(nrow(data_lag_0) * ncol(data_lag_0), 
                                   min = min_noise, max = max_noise)
  
  data_lag_0 <- data_lag_0 %>%
    group_by(v) %>%
    mutate(u = ifelse(n() > 1, median(u), u)) %>%
    ungroup() %>%
    group_by(u) %>%
    mutate(v = ifelse(n() > 1, median(v), v)) %>%
    ungroup()
  
  Emp.index <- data.frame(
    u = Empiric.df(data_lag_0[, 1], data_lag_0[, 1]),
    v = Empiric.df(data_lag_0[, 2], data_lag_0[, 2])
  )
  
  r12 <- gcmr(u ~ v, data = Emp.index, 
              marginal = beta.marg(link = "logit"), 
              cormat = arma.cormat(0, 0))
  Er12 <- exp(r12$estimate[1] + Emp.index$v * r12$estimate[2]) /
    (1 + exp(r12$estimate[1] + Emp.index$v * r12$estimate[2]))
  vtou_rho2 <- var(Er12) / var(Emp.index$u)
  
  r21 <- gcmr(v ~ u, data = Emp.index, 
              marginal = beta.marg(link = "logit"), 
              cormat = arma.cormat(0, 0))
  Er21 <- exp(r21$estimate[1] + Emp.index$u * r21$estimate[2]) /
    (1 + exp(r21$estimate[1] + Emp.index$u * r21$estimate[2]))
  utov_rho2 <- var(Er21) / var(Emp.index$v)
  
  mape_vtou <- mean(abs((Er21 - Emp.index$u) / Emp.index$u)) * 100
  mape_utov <- mean(abs((Er12 - Emp.index$v) / Emp.index$v)) * 100
  
  results[[1]] <- data.frame(
    Region_Pair = region_pair_name,
    Lag = 0,
    Direction = "V_to_U",
    rho2 = vtou_rho2,
    mape = mape_vtou
  )
  
  results[[2]] <- data.frame(
    Region_Pair = region_pair_name,
    Lag = 0,
    Direction = "U_to_V",
    rho2 = utov_rho2,
    mape = mape_utov
  )
  
  for (i in 1:lag_count) {
    data_xy <- data.frame(
      u = lag_matriks_obj[[paste0("lag_x_to_y ", i)]][, 1],
      v = lag_matriks_obj[[paste0("lag_x_to_y ", i)]][, 2]
    )
    data_yx <- data.frame(
      u = lag_matriks_obj[[paste0("lag_y_to_x ", i)]][, 1],
      v = lag_matriks_obj[[paste0("lag_y_to_x ", i)]][, 2]
    )
    
    data_xy <- data_xy + runif(nrow(data_xy) * ncol(data_xy), 
                               min = min_noise, max = max_noise)
    data_yx <- data_yx + runif(nrow(data_yx) * ncol(data_yx), 
                               min = min_noise, max = max_noise)
    
    data_xy <- data_xy %>%
      group_by(v) %>% mutate(u = ifelse(n() > 1, median(u), u)) %>% ungroup() %>%
      group_by(u) %>% mutate(v = ifelse(n() > 1, median(v), v)) %>% ungroup()
    
    data_yx <- data_yx %>%
      group_by(v) %>% mutate(u = ifelse(n() > 1, median(u), u)) %>% ungroup() %>%
      group_by(u) %>% mutate(v = ifelse(n() > 1, median(v), v)) %>% ungroup()
    
    Emp.xy <- data.frame(u = Empiric.df(data_xy[,1], data_xy[,1]),
                         v = Empiric.df(data_xy[,2], data_xy[,2]))
    Emp.yx <- data.frame(u = Empiric.df(data_yx[,1], data_yx[,1]),
                         v = Empiric.df(data_yx[,2], data_yx[,2]))
    
    r12_i <- gcmr(u ~ v, data = Emp.xy, marginal = beta.marg(link = "logit"), 
                  cormat = arma.cormat(0, 0))
    Er12_i <- exp(r12_i$estimate[1] + Emp.xy$v * r12_i$estimate[2]) /
      (1 + exp(r12_i$estimate[1] + Emp.xy$v * r12_i$estimate[2]))
    vtou_rho2_i <- var(Er12_i) / var(Emp.xy$u)
    mape_vtou_i <- mean(abs((Er12_i - Emp.xy$v) / Emp.xy$v)) * 100
    
    r21_i <- gcmr(v ~ u, data = Emp.yx, marginal = beta.marg(link = "logit"), 
                  cormat = arma.cormat(0, 0))
    Er21_i <- exp(r21_i$estimate[1] + Emp.yx$u * r21_i$estimate[2]) /
      (1 + exp(r21_i$estimate[1] + Emp.yx$u * r21_i$estimate[2]))
    utov_rho2_i <- var(Er21_i) / var(Emp.yx$v)
    mape_utov_i <- mean(abs((Er21_i - Emp.yx$u) / Emp.yx$u)) * 100
    
    results[[length(results) + 1]] <- data.frame(
      Region_Pair = region_pair_name,
      Lag = i,
      Direction = "V_to_U",
      rho2 = vtou_rho2_i,
      mape = mape_vtou_i
    )
    results[[length(results) + 1]] <- data.frame(
      Region_Pair = region_pair_name,
      Lag = i,
      Direction = "U_to_V",
      rho2 = utov_rho2_i,
      mape = mape_utov_i
    )
  }
  
  return(bind_rows(results))
}

region_configs <- list(
  list(name = "UTARA_PUSAT", lag_obj = lag_matriks, 
       data_x = jakut_lag0, data_y = jakpus_lag0,
       col_x = "Jumlah.kasus.dbd", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "UTARA_BARAT", lag_obj = lag_matriks_ub, 
       data_x = jakut_lag0, data_y = jakbar_lag0,
       col_x = "Jumlah.kasus.dbd", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "UTARA_TIMUR", lag_obj = lag_matriks_ut, 
       data_x = jakut_lag0, data_y = jaktim_lag0,
       col_x = "Jumlah.kasus.dbd", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "UTARA_SELATAN", lag_obj = lag_matriks_us, 
       data_x = jakut_lag0, data_y = jaksel_lag0,
       col_x = "Jumlah.kasus.dbd", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "PUSAT_BARAT", lag_obj = lag_matriks_pb, 
       data_x = jakpus_lag0, data_y = jakbar_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "PUSAT_TIMUR", lag_obj = lag_matriks_pt, 
       data_x = jakpus_lag0, data_y = jaktim_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "PUSAT_SELATAN", lag_obj = lag_matriks_ps, 
       data_x = jakpus_lag0, data_y = jaksel_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "BARAT_TIMUR", lag_obj = lag_matriks_bt, 
       data_x = jakbar_lag0, data_y = jaktim_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "BARAT_SELATAN", lag_obj = lag_matriks_bs, 
       data_x = jakbar_lag0, data_y = jaksel_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "TIMUR_SELATAN", lag_obj = lag_matriks_ts, 
       data_x = jaktim_lag0, data_y = jaksel_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "BARAT_PUSAT", lag_obj = lag_matriks_bp, 
       data_x = jakbar_lag0, data_y = jakpus_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD"),
  
  list(name = "TIMUR_PUSAT", lag_obj = lag_matriks_tp, 
       data_x = jaktim_lag0, data_y = jakpus_lag0,
       col_x = "Jumlah.Kasus.DBD", col_y = "Jumlah.Kasus.DBD")
)

all_results <- list()

for (cfg in region_configs) {
  cat("Memproses:", cfg$name, "\n")
  
  result <- process_region_pair(
    lag_matriks_obj = cfg$lag_obj,
    region_pair_name = cfg$name,
    data_x = cfg$data_x,
    data_y = cfg$data_y,
    col_x = cfg$col_x,
    col_y = cfg$col_y,
    lag_count = 8
  )
  
  all_results[[cfg$name]] <- result
  
}

final_results <- bind_rows(all_results)

print(final_results)