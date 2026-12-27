# Figure 6 | Paired retrieval comparisons and residual errors
# Run from the repository root with Rscript --vanilla run.R 6.
# Input checks, version labels and file paths are handled by run.R and R/study.R.
render_figure <- function(study, out, font, use_quartz) {
  # ----------------------------------------------------------------------------
  # 1. Setup, palette, number formatting
  # ----------------------------------------------------------------------------
  # R 4.2+. Physical dimensions in millimetres, x from left, y from top.
  # BioVis Design System. Adapted layouts from Top Journal Figures MCP:
  # 015 (216) combined heat map and 036 (237) subgroup forest plot.
  suppressPackageStartupMessages(library(grid))
  W <- H <- kx <- ky <- 0  # Layout state is local to this rendering.
  ink <- "#182D40"; subink <- "#445D71"; rule <- "#CFDCE6"
  pale <- "#F6F9FC"; light <- "#E9F1F9"; white <- "#FFFFFF"
  blue <- "#345C9F"; gainInk <- "#275AA0"; lossInk <- "#AE5017"
  noRagInk <- "#536881"; ragInk <- "#703E78"
  grey <- "#6B8097"; violet <- "#725C90"; mid <- "#8CAFCD"
  mc <- c(M05="#C8384D",M06="#47A3CB",M09="#C17B94")
  mn <- study$rag_models
  family <- font
  number <- function(x) format(x,trim=TRUE,big.mark=",",scientific=FALSE)
  num <- function(x) sprintf("%.2f",x)
  pct <- function(x,n) paste0(num(100*x/n),"%")
  sgn <- function(x,dp=2) paste0(ifelse(x<0,"−",ifelse(x>0,"+","")),sprintf(paste0("%.",dp,"f"),abs(x)))
  ratio <- function(x,n) paste0(number(x),"/",number(n))
  both <- function(x,n) paste0(number(x)," (",pct(x,n),")")
  cii <- function(lo,hi) paste0("(",num(lo),"–",num(hi),")")
  decode <- function(s) strtoi(strsplit(s,"",fixed=TRUE)[[1]],base=16)
  transition <- function(x,y) {
   stopifnot(length(x)==length(y),!anyNA(c(x,y)))
   n <- length(x); g <- sum(!x&y); l <- sum(x&!y)
   stopifnot(sum(y)-sum(x)==g-l)
   data.frame(n=n,start=sum(x),end=sum(y),gain=g,loss=l,both=sum(x&y),neither=sum(!x&!y),
     net=g-l,delta=100*(g-l)/n,gain_pct=100*g/sum(!x),loss_pct=100*l/sum(x))
  }
  # ----------------------------------------------------------------------------
  # 2. Rendering primitives and helpers
  # ----------------------------------------------------------------------------
  # Rendering primitives. Each panel has a local origin.
  ox <- oy <- 0
  xmm <- function(x) unit((x+ox-W/2)*kx+W/2,"mm")
  ymm <- function(y) unit((H-y-oy)*ky,"mm")
  Tt <- function(x,y,lab,sz=7.1,co=ink,b=FALSE,al="centre",rot=0) {
   grid.text(as.character(lab),xmm(x),ymm(y),just=c(al,"centre"),rot=rot,
     gp=gpar(fontfamily=family,fontsize=sz,col=co,fontface=if(b)"bold" else "plain",lineheight=1.04))
  }
  L <- function(x,y,lab,sz=7.1,co=ink,b=FALSE) Tt(x,y,lab,sz,co,b,"left")
  R <- function(x,y,lab,sz=7.1,co=ink,b=FALSE) Tt(x,y,lab,sz,co,b,"right")
  ln <- function(x,y,x1,y1,co=rule,lw=.75,lt=1) grid.segments(xmm(x),ymm(y),xmm(x1),ymm(y1),
   gp=gpar(col=co,lwd=lw,lty=lt,lineend="butt"))
  boxat <- function(x,y,w,h,co,edge=NA,lw=.65) {
   if(w>0 && h>0) grid.rect(xmm(x),ymm(y),unit(w*kx,"mm"),unit(h*ky,"mm"),just=c("left","top"),
      gp=gpar(fill=co,col=edge,lwd=lw))
  }
  sym <- function(x,y,co=blue,pch=21,size=2.3,fill=co,lwd=1.0)
   grid.points(xmm(x),ymm(y),pch=pch,size=unit(size,"mm"),gp=gpar(col=co,fill=fill,lwd=lwd))
  band <- function(y,h,i,last=FALSE,w=175) {
   if(last || i%%2==0) boxat(0,y-h/2,w,h,if(last)light else pale)
  }
  title6 <- function(tag,name,note="",w=175) {
   L(0,3.1,tag,11.6,ink,TRUE);L(6,3.1,name,8.9,ink,TRUE)
   if(nchar(note)>0) R(w,3.1,note,7.05,subink)
  }
  mlab <- function(y,i) {
   if(i<4){boxat(.3,y-1.7,1.4,3.4,mc[i]);L(3.0,y,names(mc)[i],6.95,ink,TRUE);L(10.55,y,mn[i],6.75)}
   else L(.5,y,"All models",7.4,ink,TRUE)
  }
  key <- function(x,y,lab,co,sz=7,edge=NA){
   boxat(x,y-1.1,2.8,2.2,co,edge,.50)
   L(x+4,y,lab,sz,ink,TRUE)
  }
  bar <- function(x,y,w,h,v,col,bg="#E3EAF1") {
   boxat(x,y-h/2,w,h,bg);boxat(x,y-h/2,w*v,h,col)
  }
  ci <- function(x,y,lo,hi,co=blue,s=2.25,pch=21) {
   ln(lo,y,hi,y,co,1.32);ln(lo,y-1,lo,y+1,co,.82);ln(hi,y-1,hi,y+1,co,.82)
   sym(x,y,co,pch,s,if(pch==21)white else co,1.15)
  }
  # Joint counts and conditional transitions use different denominators.
  # Matrix and legend share the same four colours, in column-major order.
  pairedCols <- c(both="#94B8DD", gain=gainInk, loss=lossInk, neither="#E5EDF6")
  matrix2 <- function(d,xx,yy,w=80) {
   a <- xx; step <- 19.5
   # The rules identify the two axes of the paired 2 x 2 matrix.
   axiscol <- "#93ADBF"
   xmid <- a+step
   for(j in 1:2)Tt(a+step*(j-.5),yy,c("Correct","Incorrect")[j],7.15,ink,TRUE)
   Tt(w-7,yy,"Total",7.05,subink,TRUE)
   header <- yy+4.55
   ln(a,header,xmid-7.7,header,axiscol,.84)
   ln(xmid+7.7,header,a+2*step,header,axiscol,.84)
   Tt(xmid,header,"With RAG",7.05,subink,TRUE)
   ymid <- yy+16.15
   rowx <- 7.15
   labelx <- a-4.45
   ln(labelx,ymid-8.3,labelx,ymid-5.8,axiscol,.84)
   ln(labelx,ymid+5.8,labelx,ymid+8.3,axiscol,.84)
   Tt(labelx,ymid,"No RAG",7.05,subink,TRUE,rot=90)
   C <- matrix(c(d$both,d$gain,d$loss,d$neither),2)
   for(i in 1:2) {
    cy <- yy+12+(i-1)*8.3;Tt(rowx,cy,c("Correct","Incorrect")[i],7.15,ink,TRUE)
    for(j in 1:2){
      m <- i+2*(j-1);boxat(a+step*(j-1),cy-4.15,step,8.3,pairedCols[m],white,1.3)
      Tt(a+step*(j-.5),cy,number(C[i,j]),8.65,if(i==j)ink else white,TRUE)
    }
    Tt(w-7,cy,number(sum(C[i,])),7.65,ink,TRUE)
   }
   Tt(rowx,yy+28,"Total",7.05,subink,TRUE)
   for(j in 1:2)Tt(a+step*(j-.5),yy+28,number(sum(C[,j])),7.55,ink,TRUE)
   Tt(w-7,yy+28,number(d$n),7.65,ink,TRUE)
  }
  emit <- function(what="all"){
   full <- what=="all"
   if(full) {W <<- 183;H <<- fullH} else {W <<- dims[[what]][1]+8;H <<- dims[[what]][2]+9}
   kx <<- if(full).98 else 1
   ky <<- if(full)255/fullH else 1
   plotone <- function(){
     grid.newpage()
     if(full) {
       ox <<- 0;oy <<- 0;decorate()
       for(i in names(panels)){
         ox <<- pos[[i]][1]+4;oy <<- pos[[i]][2]
         panels[[i]]()
       }
       ox <<- oy <<- 0;Tt(91.5,H-4.5,"Figure 6",9.4,ink,TRUE)
     } else {ox <<- 4;oy <<- 4;panels[[what]]()}
   }
   st <- file.path(out,paste0("Figure_6",if(full)"" else what))
   if(use_quartz) {
     quartz(type="pdf",file=paste0(st,".pdf"),family=family,width=W/25.4,height=H*ky/25.4,bg="white")
   } else cairo_pdf(paste0(st,".pdf"),width=W/25.4,height=H*ky/25.4,family=family,bg="white")
   tryCatch(plotone(),finally=invisible(dev.off()))
   ragg::agg_tiff(paste0(st,".tiff"),width=W,height=H*ky,units="mm",res=600,background="white",compression="lzw")
   tryCatch(plotone(),finally=invisible(dev.off()))
   invisible(st)
  }
  # ----------------------------------------------------------------------------
  # 3. Reference correctness codes for the three runs (validation only)
  # ----------------------------------------------------------------------------
  M05 <- paste0(
    "7777777777777777717777777777717777777777777777727777777777777777770775777707777777777777777771717777",
    "7770077777777777777777077777777777777777777777077777777777777777777777777777777770777777777777777777",
    "7777777777777777777777777777777717777777777777777777777777077771777777777777777717770777777777777777",
    "1777777777777777770777777777777770717777767777777777777777777777777777777770707771777747777777777777",
    "7777117777777777777777777777707177777177777777717677777777777777777777777777770777777777777777777707",
    "0777777777777777777777777777777777777777777717177777771771777777777777777777777777777777777777707177",
    "7777777777777777177777777777777777777770777777777777777777177777770770777777777777771701177717777771",
    "6777777777777777177777707777077777777777777777777177777777776777777777777717777770777777777777777777",
    "7777777777777777777677777777777777777777777777777777777777717071707177777707777717777777771770777177",
    "7777777777777777777777777777777777771777777717777727777777771717777771777777777777777777777777717777",
    "1777777776777777707777777777777777777777777777767777777777777577777777717177777777771707777777777777",
    "777777777077777777777777776777777777777707777777777777777777617777777777777")
  M06 <- paste0(
    "7777777777777777017777777707707777770777777777717707777777077777777777777717770777777777777171707777",
    "5770377777777777777777777777701770777777777707077777707777777670777770777777727770777707777770777777",
    "7777777777777777177070777777777717777177777777777077771777177771177777677770771777777077777177177777",
    "0777711771771177771107777777777770717777770177777777777077777770077777777710717170777777771777770777",
    "7777717707777717777077777777777070707177717777777777777777777717777777777771770777777777170777777117",
    "0770777777777777777777777771071077771770777707077777770771177777707700777777777777777777777777717277",
    "7777070717177777177777777777777777777771771777777777777777077777711771777777777777777717107707707717",
    "7777777177777771077177707777070777107707771777717070771777777777777777777717777717777777777777777777",
    "7777777707777107171777177777777777777777777777017771777777770771707777777777777777777777770700177177",
    "7777777771777777707767777777777777777777077777777701777777770707777101077707717777777777117777707777",
    "1777777777777711700777777177777777777777777771707777777770776077777777717077777777771717710777777777",
    "777777777177777777777777777777777717717007777777777177177777717777777777770")
  M09 <- paste0(
    "7771777777777777707777171177711777717177777777717577777777777777777777777777671777777777777070707117",
    "1710017717717777777717777771711717771777777771077011717777777177777171177717707770777717777776717177",
    "7717777777777777177076177177771707777617777777777777177717677710717177771617711717777111777777117777",
    "0177777717777777770177777117777770707171771177777111177771107711171117171616160110711111711111111711",
    "1171101111711111117711171111677011111717111117111017171711111131111716171111110111111111010111117301",
    "0171130670711111711111111110711617171011111101711171116171711131117111111111111111110711171117101017",
    "1717711171111171011171711170111117117111171111711111711111011117710170117171171777776707177707717707",
    "7777777777777777077166717777777171777711710717701671170777777777717177717777717711711170717177177777",
    "7771777777107717070377077777771777777677771777717777717777176777761777177701717767777711171710777077",
    "7771777770717716777177777171717777636777777717717717777771771761716100111711177777777711700700716171",
    "1707777017777771111773770077777171711711777111177777777700017177777711701017711777776717171717717777",
    "717171777017777777777771771777771717167717177777760017017717706177177777717")
  # ---------------------------------------------------------------------------
  # 4. Rebuild the matrix from the CSV, never from the reference strings.
  # Bits 4, 2 and 1 mark correct original, without-RAG and with-RAG answers.
  r <- study$rag
  V <- vapply(mn, function(label) {
   d <- r[r$model_version == label, ]
   d <- d[order(d$item_id), ]
   stopifnot(identical(d$item_id, 1:1175))
   k <- d$textbook_answer
   4L * (d$original == k) + 2L * (d$without == k) + 1L * (d$with == k)
  }, integer(1175L))
  coded <- sapply(list(M05, M06, M09), decode)
  stopifnot(identical(dim(V), c(1175L, 3L)), all(V == coded))
  message("Verified all 3,525 correctness codes against the RAG export.")
  # ----------------------------------------------------------------------------
  # 5. Statistics: transitions, logistic fits, forest table
  # ----------------------------------------------------------------------------
  A <- bitwAnd(V,4)>0;B <- bitwAnd(V,2)>0;C <- bitwAnd(V,1)>0
  for(nm in c("A","B","C")){v <- get(nm);dim(v) <- dim(V);assign(nm,v)}
  stopifnot(all(V>=0 & V<=7L))
  bt <- function(x,y)do.call(rbind,c(lapply(1:3,function(i)transition(x[,i],y[,i])),list(transition(x,y))))
  AB <- bt(A,B);AC <- bt(A,C);BC <- bt(B,C)
  D <- rbind(AB[4,],AC[4,],BC[4,]);tot <- BC[4,]
  stopifnot(all(AC$net-AB$net==BC$net),all(BC$both+BC$gain+BC$loss+BC$neither==BC$n))
  print(list(AB=AB,AC=AC,BC=BC))
  accuracy <- cbind(AB$start,AB$end,AC$end)
  K <- rowSums(!A)
  ks <- 1:3
  shared <- function(k){
   w <- !A & (K==k)
   g <- c(colSums(w&C),sum(w&C));n <- c(colSums(w),sum(w))
   list(g=g,n=n,q=sum(K==k))
  }
  Z <- lapply(ks,shared)
  stopifnot(sum(sapply(Z,function(z)z$n[4]))==sum(!A))
  print(Z)
  # Panel e fits use the original English and with-RAG columns only.
  # Same risk set as panel f: only initially incorrect model-item observations.
  error_records <- function(a,c,columns=seq_len(ncol(a)),min_k=1L) {
   aa <- a[,columns,drop=FALSE]; cc <- c[,columns,drop=FALSE]
   k <- rowSums(!aa)
   ij <- which(!aa & (k>=min_k),arr.ind=TRUE)
   data.frame(item=ij[,1],model=factor(names(mc)[columns[ij[,2]]],levels=names(mc)[columns]),
              others=k[ij[,1]]-1L,still_wrong=as.integer(!cc[ij]))
  }
  # Sandwich covariance with item clusters and CR1 finite-sample correction.
  fit_logit <- function(form,d) {
   m <- glm(form,data=d,family=binomial(link="logit"))
   X <- model.matrix(m); mu <- fitted(m)
   U <- rowsum(X*as.numeric(m$y-mu),d$item,reorder=FALSE)
   G <- nrow(U); N <- nrow(X); p <- ncol(X)
   stopifnot(m$converged,all(is.finite(coef(m))),G>1L,N>p,m$rank==p)
   inv <- solve(crossprod(X*sqrt(mu*(1-mu))))
   V <- (G/(G-1))*((N-1)/(N-p))*inv%*%crossprod(U)%*%inv
   list(fit=m,V=V,N=N,G=G)
  }
  wald <- function(m,contrast) {
   b <- drop(contrast%*%coef(m$fit))
   se <- sqrt(diag(contrast%*%m$V%*%t(contrast)))
   z <- qnorm(.975)
   data.frame(OR=unname(exp(b)),lo=unname(exp(b-z*se)),hi=unname(exp(b+z*se)))
  }
  common <- function(d) {
   fit <- fit_logit(still_wrong~model+others,d)
   contrast <- matrix(as.numeric(names(coef(fit$fit))=="others"),nrow=1)
   cbind(records=fit$N,items=fit$G,wald(fit,contrast))
  }
  err <- error_records(A,C)
  stopifnot(nrow(err)==sum(!A),length(unique(err$item))==sum(K>0),sum(err$still_wrong)==AC$neither[4])
  # Conditional slopes from one model-by-count interaction fit. Construct a
  # within-model 0-to-1 contrast on the logit scale to avoid reference ambiguity.
  flex <- fit_logit(still_wrong~model*others,err)
  design <- function(k) {
   new <- data.frame(model=factor(names(mc),levels=levels(err$model)),others=rep(k,3))
   model.matrix(delete.response(terms(flex$fit)),new,contrasts.arg=flex$fit$contrasts)
  }
  indiv <- wald(flex,design(1)-design(0))
  pooled <- common(err)
  ORtab <- cbind(data.frame(stratum=c(names(mc),"Adjusted"),initial=AC$n-AC$start,
                           residual=AC$neither),
                 rbind(indiv,pooled[,c("OR","lo","hi")]))
  # Fit each sensitivity model on its own set of initial errors.
  # Excluding M09 also recomputes the number of initially incorrect models.
  shared_data <- error_records(A,C,min_k=2L)
  excluded_data <- error_records(A,C,columns=1:2)
  sensitivity <- rbind(all_initial_errors=pooled,
                       shared_only=common(shared_data),
                       without_M09=common(excluded_data))
  s_rows <- cbind(data.frame(stratum=c("Shared only","Without M09"),
                              initial=sensitivity$records[2:3],
                              residual=c(sum(shared_data$still_wrong),sum(excluded_data$still_wrong))),
                  sensitivity[2:3,c("OR","lo","hi")])
  forest_rows <- rbind(ORtab,s_rows)
  forest_rows$questions <- c(vapply(seq_len(3),function(i)
    length(unique(err$item[as.integer(err$model)==i])),integer(1)),sensitivity$items)
  stopifnot(all(forest_rows$questions[1:3]==forest_rows$initial[1:3]),
            all(forest_rows$residual<=forest_rows$initial),
            forest_rows$initial[5]==sum(vapply(Z[2:3],function(z)z$n[4],numeric(1))),
            forest_rows$residual[5]==sum(vapply(Z[2:3],function(z)z$n[4]-z$g[4],numeric(1))),
            forest_rows$initial[6]==sum(forest_rows$initial[1:2]),
            forest_rows$residual[6]==sum(forest_rows$residual[1:2]))
  print(forest_rows,digits=7)

  # ----------------------------------------------------------------------------
  # 6. Panels a-f
  # ----------------------------------------------------------------------------
  panel_a <- function(){
   title6("a","Accuracy by retrieval condition","3 models  ×  1,175 questions")
   L(.4,10.3,"Model",7.05,subink,TRUE);R(41.8,10.3,"n",7.2,subink,TRUE)
   xx <- function(v)45.6+44.5*(v-.50)/.50
   cx <- c(104,132.1,160.6)
   for(j in 1:3){
     if(j!=1)sym(cx[j]-11.5,10.25,c(grey,noRagInk,ragInk)[j],if(j==2)21 else 23,2.7,if(j==2)white else ragInk,1.2)
     L(cx[j]-if(j==1)5.2 else 8.6,10.25,c("Original","Without RAG","With RAG")[j],6.98,ink,TRUE)
   }
   ln(0,13.3,175,13.3)
   for(i in 1:4)band(17+(i-1)*7.45,7.45,i,i==4)
   for(t in seq(.5,1,.1)){
     ln(xx(t),13.3,xx(t),43.1,"#C3D2E0",.52)
     Tt(xx(t),10.35,paste0(round(100*t),"%"),6.45,subink)
   }
   for(i in 1:4){
    y <- 17+(i-1)*7.45;mlab(y,i);n <- AC$n[i];v <- accuracy[i,]/n
    R(41.8,y,number(n),7.16,ink,i==4)
    ln(xx(v[2]),y,xx(v[3]),y,"#87A9C1",2.2)
    sym(xx(v[2]),y,noRagInk,21,2.53,white,1.2);sym(xx(v[3]),y,ragInk,23,2.75,ragInk,.9)
    for(j in 1:3){
     Tt(cx[j],y,both(accuracy[i,j],n),7.05,c(subink,noRagInk,ragInk)[j],i==4 || j==3)
    }
   }
  }
  panel_b <- function(){
   title6("b","Paired answers across models","",78)
   matrix2(tot,22,10,76.5)
   # The legend follows the 2 x 2 table. Each pair refers to the same model and item.
   key(.12,42.65,"Correct in both",pairedCols["both"],6.90,"#739FC9")
   key(40.2,42.65,"Correct to incorrect",pairedCols["loss"],6.90)
   key(.12,46.70,"Incorrect to correct",pairedCols["gain"],6.90)
   key(40.2,46.70,"Incorrect in both",pairedCols["neither"],6.90,"#A6BAD2")
  }
  panel_c <- function(){
   title6("c","Net change across comparisons","",91)
   L(0,10,"Comparison",6.95,subink,TRUE);Tt(40,10,"Gains",6.95,gainInk,TRUE)
   Tt(52.5,10,"Losses",6.95,lossInk,TRUE);Tt(64,10,"Net",6.95,ink,TRUE);R(91,10,"Change (pp)",6.95,subink,TRUE)
   ln(0,13.3,91,13.3)
   for(i in 1:3){
    y <- 17.1+(i-1)*7.7;band(y,7.7,i,i==3,91)
    L(.15,y,c("Original to no RAG","Original to RAG","No RAG to RAG")[i],7.05,ink,i==3)
    Tt(40,y,D$gain[i],7.5,gainInk,TRUE);Tt(52.5,y,D$loss[i],7.5,lossInk,TRUE)
    Tt(64,y,sgn(D$net[i],0),7.1,ink,TRUE)
    bar(70.5,y,8,2.8,D$delta[i]/15,"#526580","#D8E2ED")
    R(91,y,sgn(D$delta[i]),7.18,ink,TRUE)
   }
   L(0,45,"Net = gains minus losses. Change (pp) = 100 × net / 3,525.",7.03,subink)
  }
  panel_d <- function(){
   title6("d","Corrections and new errors by model","Without RAG to with RAG")
   L(.4,10.9,"Model",7.1,subink,TRUE)
   key(39,10.8,"Correction rate (%)",gainInk,7.1)
   key(93.5,10.8,"New error rate (%)",lossInk,7.1)
   R(151.8,10.8,"Net",7.1,subink,TRUE);R(174.8,10.8,"Change (pp)",7,subink,TRUE)
   Tt(73.6,16,"n / incorrect (%)",6.7,subink)
   Tt(127,16,"n / correct (%)",6.7,subink)
   ln(0,19.3,175,19.3)
   for(i in 1:4) band(23.3+8*(i-1),8,i,i==4)
   for(j in 1:2)for(t in 0:2) {
     x <- c(36.8,90.3)[j]+t*9.8
     ln(x,19.3,x,51.3,if(!t)grey else rule,.6);Tt(x,16,c(50,2.5)[j]*t,6.5,subink)
   }
   for(i in 1:4){
    y <- 23.3+8*(i-1);mlab(y,i);d <- BC[i,]
    boxat(36.8,y-1.85,19.6*d$gain_pct/100,3.7,gainInk)
    boxat(90.3,y-1.85,19.6*d$loss_pct/5,3.7,lossInk)
    Tt(73.6,y,paste0(ratio(d$gain,d$n-d$start)," (",num(d$gain_pct),"%)"),7.05,ink,i==4)
    Tt(127,y,paste0(ratio(d$loss,d$start)," (",num(d$loss_pct),"%)"),7.05,ink,i==4)
    R(151.8,y,sgn(d$net,0),7.35,ink,TRUE);R(174.8,y,sgn(d$delta),7.35,ink,TRUE)
   }
  }
  panel_e <- function(){
   title6("e","Odds of remaining incorrect with RAG","Per additional model initially wrong")
   qx <- 42.6
   rx <- 67.5
   xx <- function(v) 87.9+(log2(v)+1)*11.52
   L(.4,10.0,"Model or analysis",7.1,subink,TRUE)
   Tt(qx,10.0,"Questions",6.95,subink,TRUE)
   Tt(rx,10.0,"Still wrong / initial errors (%)",6.73,subink,TRUE)
   Tt(xx(sqrt(.5*16)),10.0,"Odds ratio",7.05,subink,TRUE)
   R(174.8,10.0,"OR (95% CI)",7.1,subink,TRUE)
   rh <- 6.55
   top <- 13.4
   end1 <- top+rh*4
   top2 <- end1+6.3
   end2 <- top2+rh*2
   yy <- c(top+rh*(0:3+.5),top2+rh*(0:1+.5))
   for(i in 1:6)band(yy[i],rh,i,i==4)
   ln(0,top,175,top)
   ln(0,end1,175,end1,"#B8CADC",.73)
   L(.45,end1+3.2,"Sensitivity analyses (adjusted ORs)",7.03,subink,TRUE)
   ln(0,top2,175,top2,rule,.68)
   ln(0,end2,175,end2,rule,.68)
   for(t in c(.5,1,2,4,8,16)){
    x <- xx(t)
    for(g in list(c(top,end1),c(top2,end2)))
     ln(x,g[1],x,g[2],if(t==1)subink else rule,if(t==1)1.02 else .55,if(t==1)2 else 1)
    Tt(x,end2+3.03,t,6.64,subink,t==1)
   }
   for(i in 1:6){
    y <- yy[i];d <- forest_rows[i,];pool <- i==4
    if(i<=3) mlab(y,i)
    if(pool) L(.45,y,"All models (adjusted OR)",7.0,ink,TRUE)
    if(i>4) L(.45,y,c("≥2 models initially wrong","Excluding DeepSeek-V4-Pro")[i-4],6.91,ink)
    Tt(qx,y,number(d$questions),7.05,ink,pool)
    Tt(rx,y,paste0(ratio(d$residual,d$initial)," (",pct(d$residual,d$initial),")"),7.05,ink,pool)
    ci(xx(d$OR),y,xx(d$lo),xx(d$hi),if(i<=3)ink else blue,
       if(pool)2.93 else if(i>4)2.12 else 2.36,if(pool)23 else if(i>4)22 else 21)
    R(174.8,y,paste(num(d$OR),cii(d$lo,d$hi)),7.21,if(pool)blue else ink,pool)
   }
   L(.40,end2+3.03,"Standard errors clustered by question.",6.7,subink)
  }
  panel_f <- function(){
   title6("f","Corrections by number of models initially wrong","Original answer to RAG")
   L(.3,10.6,"Models wrong",6.95,subink,TRUE);Tt(30,10.6,"Items",6.95,subink,TRUE)
   for(i in 1:4){
    x <- 38+34.3*(i-1)
    if(i<4) {
     boxat(x+.5,9,1.25,3.2,mc[i]);Tt(x+18,10.6,paste(names(mc)[i],mn[i]),6.48,ink,TRUE)
    }else Tt(x+17,10.6,"All models",7,ink,TRUE)
   }
   for(j in ks){
    yy <- 18.3+7.6*(j-1);z <- Z[[j]]
    if(j==2)boxat(0,yy-3.8,37.8,7.6,pale)
    Tt(2.75,yy,j,7.2,ink,TRUE)
    for(k in 1:3)sym(8+4.8*(k-1),yy,if(k<=j)ink else "#ACBCCB",21,2.35,if(k<=j)ink else white,.85)
    Tt(30,yy,z$q,7.35,ink,TRUE)
    for(i in 1:4){
     x <- 38+34.3*(i-1);r <- z$g[i]/z$n[i]
     co <- rgb(colorRamp(c("#F2F7FC","#A9C9E6","#295496"))(r),maxColorValue=255)
     boxat(x,yy-3.8,34.3,7.6,co,white,1.05)
     Tt(x+17.15,yy,paste0(ratio(z$g[i],z$n[i])," (",pct(z$g[i],z$n[i]),")"),6.98,if(r>.77)white else "#041422",i==4)
    }
   }
   L(0,41.9,"Each cell shows corrections / original errors (%). Darker blue indicates a higher correction rate.",6.95,subink)
  }
  # ----------------------------------------------------------------------------
  # 7. Layout, decoration and output
  # ----------------------------------------------------------------------------
  panels <- list(a=panel_a,b=panel_b,c=panel_c,d=panel_d,e=panel_e,f=panel_f)
  dims <- list(a=c(175,44),b=c(78,48),c=c(91,48),d=c(175,52),e=c(175,65),f=c(175,45))
  pos <- list(a=c(0,4),b=c(0,51.3),c=c(84,51.3),d=c(0,103.2),e=c(0,157.55),f=c(0,225.3))
  fullH <- 279
  decorate <- function(){
   for(y in c(49,100.9,156,223))ln(4,y,179,y,rule,.84)
   ln(84.3,53,84.3,97,rule,.75)
  }
  emit("all")
  message("Wrote Figure_6.pdf and .tiff")
}
