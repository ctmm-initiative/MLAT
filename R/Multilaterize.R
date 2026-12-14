## Estimating animal location from UHF and VHF telemetry data

Multilaterize<-function(Tracking,Node,RSSIpar,debias=FALSE,Start=NULL,
                        precision=1/2,max_iter=100000,...){
  UseMethod("Multilaterize")
}


Multilaterize.data.frame<-function(Tracking,Node,RSSIpar,debias=FALSE,Start=NULL,
                    precision=1/2,max_iter=100000,...){

  if(!inherits(Tracking,"data.frame")){
    stop(" 'Tracking data' must be a data.frame objects")
  }
  
  if(nrow(Tracking)<3){
    stop(" 'Tracking data' must have at least 3 detections")
    
  }
  
  if(!inherits(RSSIpar,"data.frame")){
    stop(" 'RSSIpar' must be a data.frame objects")
  }
  
  ## Check required columns for tracking data
  required_cols <- c("node.ID","tag.ID","tag_rssi","timestamp")
  missing_cols <- required_cols[!required_cols %in% names(Tracking)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns for 'data': ", paste(missing_cols, collapse = ", "))
  }
  
  ## Check required columns for Node location data
  required_cols <- c("UTM.x", "UTM.y", "node.ID", "start_date","end_date")
  missing_cols <- required_cols[!required_cols %in% names(Node)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns for 'data': ", paste(missing_cols, collapse = ", "))
  }
  
  ## Check required columns for the gamma parameters associated with each RSSI
  required_cols <- c("RSSI", "Shape", "Rate")
  missing_cols <- required_cols[!required_cols %in% names(RSSIpar)]
  if (length(missing_cols) > 0) {
    stop("Missing required columns for 'RSSIpar': ", paste(missing_cols, collapse = ", "))
  }
  
  
  ## Take only the RSS value and create a dataframe 
  Pred_df<-data.frame(RSSI=Tracking$tag_rssi)
  
  ## Get shape parameter for each RSSI observation
  Shape<-RSSIpar$Shape[match(Pred_df$RSSI,RSSIpar$RSSI)]
  
  ## Get lambda parameter for each RSSI observation
  lambda<-RSSIpar$Rate[match(Pred_df$RSSI,RSSIpar$RSSI)]
  
  ## Match the node which detected the transmitter signal 
  Idx_list <- rep(NA_integer_, nrow(Tracking))
  
  for(i in seq_len(nrow(Tracking))){
    
    Idx<-which(Node$node.ID==Tracking$node.ID[i] &
                 Node$start_date<= Tracking$timestamp[i] & 
                 Node$end_date>=Tracking$timestamp[i])
    
    if (length(Idx) > 0L) {
      Idx_list[i] <- Idx[1L]
    }
  }
  
  # Keep only Tracking rows with a matching Node
  keep <- !is.na(Idx_list)
  Idx_list <- Idx_list[keep]
  Detected_node <- Node[Idx_list, , drop = FALSE]
  
  ## Location matrix of nodes at this timestamp
  r_i<-as.matrix(Detected_node[,c("UTM.x","UTM.y")])
  
  ## Initials
  r<- if (is.null(Start)) {
    c(mean(Detected_node$UTM.x, na.rm = TRUE),
      mean(Detected_node$UTM.y, na.rm = TRUE))
  } else {
    if (length(Start) != 2) stop("'Start' must be a vector of length 2")
    Start
  }
  
  ## Small constant to avoid division by zero
  eps<-1e-10
  
  Converged<-FALSE
  hess_inv <- NULL
  
  for(t in 1:max_iter){
    
    ## Deviation from current estimates to node locations
    Diff<-sweep(r_i,2,r)
    Diff<--Diff
    
    ## Calculate squared distance 
    D2<-rowSums(Diff^2) + eps
    
    ## Number of rows
    n_nodes<-nrow(r_i)
    
    ## Number of parameters
    n_params<-length(r)
    
    if(!debias){
    ## Calculate Gradient
    Grad<-2*colSums((lambda-((Shape-3/2)/D2))*Diff)
    
    
    ## Calculate Hessian matrix
    hess<-matrix(0,n_params,n_params)
    
    for(i in 1:n_nodes){
      
      V<-Diff[i,]
      
      OuterV<-tcrossprod(V)
      
      T1<-(lambda[i]-((Shape[i]-3/2)/D2[i]))*diag(n_params)
      
      T2<-2*((Shape[i]-3/2)/D2[i]^2)*OuterV
      
      
      hess<-hess + 2*(T1 + T2)
    }
    
    }else{
      
      ## Debias
      
      ## Calculate Gradient
      Shp_prime<-((Shape-1)*(Shape-3/2))/Shape
      Grad<-2*colSums((lambda-(Shp_prime/D2))*Diff)
      
      
      ## Calculate Hessian matrix
      hess<-matrix(0,n_params,n_params)
      
      ## First order debiased Hessian matrix
      Dhess<-matrix(0,n_params,n_params)
      
      for(i in 1:n_nodes){
        
        V<-Diff[i,]
        
        OuterV<-tcrossprod(V)
        
        Shp_primeH<-((Shape[i]-1)*(Shape[i]-3/2))/Shape[i]
        T1<-(lambda[i]-(Shp_primeH/D2[i]))*diag(n_params)
        T2<-2*(Shp_primeH/D2[i]^2)*OuterV
        hess<-hess + 2*(T1 + T2)
        
        ## First-order debiased covariance matrix
        DShp_primeH<-((Shape[i]-1/2)*(Shape[i]-3/2))/Shape[i]
        DT1<-(lambda[i]-(DShp_primeH/D2[i]))*diag(n_params)
        DT2<-2*(DShp_primeH/D2[i]^2)*OuterV
        Dhess<-Dhess + 2*(DT1 + DT2)
      
      } 
      
    }
    
    
    
    ## The step for updating the location
    Step<-solve(hess,Grad)
    
    ## Update location
    r_new<-r-Step
    
    
    ## Convergence check
    if(sqrt(sum((r_new-r)^2))<.Machine$double.eps^precision){
      
      message("Convergence achieved after: ",t, " iterations\n")
      
      Converged<-TRUE
      
      r<-r_new
      
      break
    }
    
    
    if(!debias){
      ## Calculate the inverse of the matrix with robust matrix inversion
      hess_inv <- tryCatch(
        solve(hess),
        error = function(e) {
          if (requireNamespace("MASS", quietly = TRUE)) {
            MASS::ginv(hess)
          } else {
            stop("Hessian is singular and MASS package is not available")
          }
        }
      )
    }else{
      ## Calculate the inverse of the matrix with robust matrix inversion
      hess_inv <- tryCatch(
        solve(Dhess),
        error = function(e) {
          if (requireNamespace("MASS", quietly = TRUE)) {
            MASS::ginv(Dhess)
          } else {
            stop("Hessian is singular and MASS package is not available")
          }
        }
      )
    }
    
    r<-r_new
    
    
    
  }
  
  if(!Converged){
    
    warning("The estimates has not converged after ",
            max_iter,"iterations")
  }
  ## Return results
  return(data.frame(
    tag.local.identifier = Tracking$tag.ID[1],
    timestamp = Tracking$timestamp[1],
    UTM.x= r[1],
    UTM.y= r[2],
    COV.xx=hess_inv[1,1],
    COV.yy=hess_inv[2,2],
    COV.xy=hess_inv[2,1],
    COV.yx=hess_inv[1,2]
  ))
  
}


