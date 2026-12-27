# Figure 4 | Stem length and question polarity without instructions
# Run from the repository root with Rscript --vanilla run.R 4.
# Input checks, version labels and file paths are handled by run.R and R/study.R.
render_figure <- function(study, out, font, use_quartz) {
  suppressPackageStartupMessages(library(mgcv))
  suppressPackageStartupMessages(library(lme4))
  library(grid)
  # The study export supplies stem lengths, without the question text.
  df <- study$master
  key <- study$models
  modelCols <- c(M01="#175997", M02="#E18125", M03="#008978", M04="#9B519B",
                 M05="#C8384D", M06="#47A3CB", M07="#888F1D", M08="#574091",
                 M09="#C17B94", M10="#344851")
  stopifnot(identical(names(modelCols),sprintf("M%02d",1:10)), !anyDuplicated(modelCols))
  id <- sprintf("M%02d",1:10)
  x <- subset(df,test_condition=="No instruction")
  stopifnot(all(x$answer_match==as.integer(substr(x$textbook_answer,1,1)==substr(x$model_answer,1,1))))
  d <- data.frame(qid=factor(x$item_id),model=factor(x$model_version,levels=key),knowledge=factor(x$knowledge),
   L=x$stem_chars,pol=x$polarity,y=x$answer_match)
  stopifnot(!anyNA(d),all(table(d$qid,d$model)==1),nrow(d)==11750,sum(d$y)==9135)
  d <- d[order(d$model,d$qid),]
  d$z <- (d$L-100)/100
  q <- unique(d[,c("qid","knowledge","L","pol")])
  Y <- matrix(d$y,ncol=10,dimnames=list(NULL,id))
  stopifnot(nrow(q)==1175,all(q$L==d$L),all(q$knowledge==d$knowledge),all(q$pol==d$pol))
  z95 <- qnorm(.975)

  # 2a. 面板 a：每题准确率的准二项 GAM（每道题的分母固定为十个模型）。
  q$hits <- rowSums(Y)
  ga <- gam(cbind(hits,10-hits)~s(L,bs="cr",k=5),data=q,family=quasibinomial(),method="REML")
  len <- 20:600
  ap <- predict(ga,data.frame(L=len),type="link",se.fit=TRUE)
  ac <- cbind(L=len,est=100*plogis(ap$fit),lo=100*plogis(ap$fit-z95*ap$se.fit),hi=100*plogis(ap$fit+z95*ap$se.fit))

  # 2b. 面板 b：按模型拟合二项 GAM，用知识领域构成加权。delta 法估计点态标准误。
  w <- as.numeric(prop.table(table(q$knowledge)))
  curveOne <- function(j) {
   m <- gam(y~knowledge+s(L,bs="cr",k=5),data=d[d$model==key[j],],family=binomial(),method="REML")
   X <- predict(m,newdata=expand.grid(L=len,knowledge=levels(q$knowledge)),type="lpmatrix")
   p <- plogis(drop(X%*%coef(m)))
   mu <- drop(matrix(p,nrow=length(len))%*%w)
   G <- rowsum(X*(p*(1-p)*rep(w,each=length(len))),rep(seq_along(len),length(w)),reorder=FALSE)
   se <- sqrt(rowSums((G%*%vcov(m,unconditional=TRUE))*G))
   cbind(L=len,est=100*mu,lo=100*pmax(0,mu-z95*se),hi=100*pmin(1,mu+z95*se))
  }
  cur <- lapply(1:10,curveOne)

  # 2c. 面板 c：只在图示的七个长度处预测，各模型使用同一知识领域构成。
  repL <- seq(50,350,by=50)
  curveOne <- function(j) {
   m <- gam(y~knowledge+s(L,bs="cr",k=5),data=d[d$model==key[j],],family=binomial(),method="REML")
   X <- predict(m,newdata=expand.grid(L=repL,knowledge=levels(q$knowledge)),type="lpmatrix")
   p <- plogis(drop(X%*%coef(m)))
   100 * drop(matrix(p, nrow = length(repL)) %*% w)
  }
  heat <- t(vapply(seq_along(key), curveOne, numeric(length(repL))))

  # 2d. 面板 d：题干增加 100 个字符的预测准确率变化；题号为随机截距，十项检验做 BH 校正。
  qz <- unique(d[,c("qid","knowledge","L","pol","z")])
  stopifnot(nrow(qz)==1175,all(qz$L==d$L),all(qz$knowledge==d$knowledge),all(qz$pol==d$pol))
  control <- glmerControl(optimizer="bobyqa",optCtrl=list(maxfun=200000))
  fit <- glmer(y~z*model+knowledge+(1|qid),d,family=binomial(),control=control)
  reduced <- glmer(y~z+model+knowledge+(1|qid),d,family=binomial(),control=control)
  lrt <- anova(reduced,fit,test="Chisq")
  beta <- fixef(fit); V <- as.matrix(vcov(fit))
  fc <- delete.response(terms(nobars(formula(fit))))
  effect <- function(j,qq=qz) {
   nd <- transform(qq,model=factor(key[j],levels=key))
   X <- model.matrix(fc,nd)[,names(beta)]
   X1 <- model.matrix(fc,transform(nd,z=z+1))[,names(beta)]
   p <- plogis(drop(X%*%beta)); p1 <- plogis(drop(X1%*%beta))
   G <- colMeans(X1*(p1*(1-p1))-X*(p*(1-p)))
   se <- sqrt(drop(G%*%V%*%G))*100
   est <- mean(p1-p)*100
   c(est=est,lo=est-z95*se,hi=est+z95*se,p=2*pnorm(-abs(est/se)))
  }
  ef <- as.data.frame(t(sapply(1:10,effect)))
  ef$BH <- p.adjust(ef$p,"BH")

  # 2e. 面板 e：正向题与负向题的准确率比较；分组重抽样 20,000 次，计算负向减正向的差及区间。
  pos <- q$pol=="positive"; neg <- q$pol=="negative"
  stopifnot(sum(pos)==739,sum(neg)==436)
  p1 <- colMeans(Y[pos,]); p2 <- colMeans(Y[neg,])
  set.seed(1215)
  boot <- function(A,B=20000) {
   n <- nrow(A)
   do.call(rbind,lapply(seq_len(B/250),function(b)crossprod(rmultinom(250,n,rep(1,n)),A)/n))
  }
  bp <- boot(Y[pos,]); bn <- boot(Y[neg,])
  ci <- function(a) t(apply(a*100,2,quantile,probs=c(.025,.975),names=FALSE))
  ep_e <- data.frame(pos=p1*100,neg=p2*100,diff=(p2-p1)*100,lo=ci(bn-bp)[,1],hi=ci(bn-bp)[,2])
  pooled <- colMeans(Y)
  ep_e$p <- 2*pnorm(-abs((p2-p1)/sqrt(pooled*(1-pooled)*(1/sum(pos)+1/sum(neg)))))
  ep_e$BH <- p.adjust(ep_e$p,"BH")

  # 2f. 面板 f：正向题与负向题间的模型名次变化及双侧精确 Spearman 置换检验。
  stopifnot(!anyDuplicated(p1),!anyDuplicated(p2))
  ep_f <- data.frame(r1 = rank(-p1), r2 = rank(-p2))
  rho <- cor(ep_f$r1,ep_f$r2)
  tailN <- function(left,k,budget){
   if(budget<0)return(0)
   if(length(left)==1)return(as.numeric((left-k)^2<=budget))
   sel <- which((left-k)^2<=budget)
   sum(vapply(sel,function(t)tailN(left[-t],k+1,budget-(left[t]-k)^2),numeric(1)))
  }
  prho <- min(1,2*tailN(1:10,1,sum((ep_f$r1-ep_f$r2)^2))/factorial(10))

  # 3. 六个面板共用的字号、配色与画布（毫米）。文字与符号的位置坐标仍是各面板的局部坐标，
  #    由 helpers(ox, oy) 加上面板偏移后画到 190 × 265 mm 的组合画布上。
  W <- 190; H <- 265
  L0 <- 4; width <- 88
  ink <- "#101C2D"; mute <- "#263D59"; gridcol <- "#C1CDDD"; stripe <- "#E5ECF6"
  blue <- "#153D7D"; plum <- "#74376A"; contrastInk <- "#435770"; white <- "#FFFFFF"
  mm <- function(x)unit(x,"mm")

  # 面板相对于整页左上角的偏移量（毫米）。
  OX <- c(a=0,  b=94, c=0, d=94, e=0, f=94)
  OY <- c(a=0,  b=0,  c=91.95, d=91.95, e=167.8, f=167.8)

  helpers <- function(ox, oy) {
    ux <- function(x) unit(ox + x, "mm")
    uy <- function(y) unit(H - (oy + y), "mm")
    txt <- function(x,y,s,sz=7,a="centre",co=ink,b=FALSE,rot=0)
      grid.text(s,ux(x),uy(y),just=c(a,"centre"),rot=rot,
                gp=gpar(fontfamily=font,fontsize=sz,fontface=ifelse(b,"bold","plain"),col=co))
    seg <- function(x,y,u,v,co=gridcol,lw=.65,lt=1)
      grid.segments(ux(x),uy(y),ux(u),uy(v),gp=gpar(col=co,lwd=lw,lty=lt,lineend="butt"))
    boxx <- function(x,y,w,h,c,edge=NA,lw=.5)
      grid.rect(ux(x),uy(y),mm(w),mm(h),gp=gpar(fill=c,col=edge,lwd=lw))
    dot <- function(x,y,col,sz=1.9,shape=21,edge=col,wd=.45)
      grid.points(ux(x),uy(y),pch=shape,size=mm(sz),gp=gpar(col=edge,fill=col,lwd=wd))
    poly <- function(x,y,fill) grid.polygon(ux(x),uy(y),gp=gpar(fill=fill,col=NA))
    ln <- function(x,y,c,lw=1.25) grid.lines(ux(x),uy(y),gp=gpar(col=c,lwd=lw,linejoin="round"))
    hd <- function(x,y,tag,s){txt(x,y,tag,10.8,"left","black",TRUE);txt(x+5.3,y,s,8.15,"left","black",TRUE)}
    list(ux=ux,uy=uy,txt=txt,seg=seg,boxx=boxx,dot=dot,poly=poly,ln=ln,hd=hd)
  }

  # ---- 面板 a：题干长度与每题准确率 ----
  draw_a <- function() {
    h <- helpers(OX["a"],OY["a"])
    txt <- h$txt; seg <- h$seg; boxx <- h$boxx; dot <- h$dot; poly <- h$poly; ln <- h$ln; hd <- h$hd
    band <- function(data,X,F,col,fill,wd){
     poly(X(c(data[,"L"],rev(data[,"L"]))),F(c(data[,"lo"],rev(data[,"hi"]))),fill)
     ln(X(data[,"L"]),F(data[,"est"]),col,wd)
    }
    hd(L0,6.45,"a","Accuracy across all models")
    txt(L0,12.35,"1,175 questions    ·    10 models per question",6.9,"left",mute)
    boxx(74,6.4,7.3,2.2,"#DCC5DA")
    seg(70.35,6.4,77.65,6.4,plum,1.65)
    txt(79,6.45,"95% CI",6.65,"left",mute)
    x0 <- 15.65; x1 <- L0+width-.62
    top <- 18; bot <- 82.4
    X <- function(v)x0+(x1-x0)*(v-20)/580
    F <- function(a)bot-(bot-top)*a/100
    ticks <- seq(0,100,25)
    seg(x0,F(ticks),x1,F(ticks),gridcol,.72)
    txt(x0-1.5,F(ticks),ticks,6.65,"right",mute)
    txt(L0+1.45,(top+bot)/2,"Question-level accuracy (%)",7.25,rot=90)
    dot(X(q$L),F(q$hits*10),"#284A7978",1.06,21,NA)
    band(ac,X,F,plum,"#9F68975C",2.15)
    seg(x0,top,x0,bot,mute,.89);seg(x0,bot,x1,bot,mute,.89)
    t <- c(20,100,200,300,400,500,600)
    seg(X(t),bot,X(t),bot+.9,mute,.77)
    txt(X(t),bot+3.5,t,6.7,co=mute)
    txt((x0+x1)/2,bot+7.75,"Stem length (characters)",7.18)
  }

  # ---- 面板 b：各模型按题干长度的调整准确率（10 个分面） ----
  draw_b <- function() {
    h <- helpers(OX["b"],OY["b"])
    txt <- h$txt; seg <- h$seg; boxx <- h$boxx; poly <- h$poly; ln <- h$ln; hd <- h$hd
    band <- function(data,X,F,col,fill,wd){
     poly(X(c(data[,"L"],rev(data[,"L"]))),F(c(data[,"lo"],rev(data[,"hi"]))),fill)
     ln(X(data[,"L"]),F(data[,"est"]),col,wd)
    }
    hd(L0,6.45,"b","Adjusted accuracy by model")
    bot <- 82.4
    boxx(L0+70,6.4,7.3,2.2,"#D5DCE3")
    seg(L0+66.35,6.4,L0+73.65,6.4,mute,1.65)
    txt(L0+75,6.45,"95% CI",6.65,"left",mute)
    # Five rows of two facets, read left-to-right. Each facet is named in full.
    for(j in 1:10){
     cc <- (j-1)%%2; rr <- (j-1)%/%2
     l <- L0+10.5+40.7*cc; r <- l+36.4
     t0 <- 15.48+rr*14.29; b0 <- t0+9.76
     Xj <- function(v)l+(v-20)*(r-l)/580
     Fj <- function(a)b0-a*(b0-t0)/100
     boxx(l+1.1,t0-1.84,1.24,2.22,modelCols[j])
     txt(l+2.65,t0-1.84,paste(id[j]," ",key[j]),6.3,"left",ink,TRUE)
     seg(l,Fj(c(0,50,100)),r,Fj(c(0,50,100)),gridcol,.56)
     if(cc==0) txt(l-1.02,Fj(c(0,50,100)),c(0,50,100),5.7,"right",mute)
     band(cur[[j]],Xj,Fj,modelCols[j],adjustcolor(modelCols[j],alpha.f=.26),1.46)
     sl <- unique(q$L)
     seg(Xj(sl),b0+.06,Xj(sl),b0+.56,"#274D8090",.30)
     seg(l,t0,l,b0,mute,.53);seg(l,b0,r,b0,mute,.53)
     if(rr==4) txt(Xj(c(100,300,500)),b0+3.55,c(100,300,500),6.3,co=mute)
    }
    txt(L0+1,48.925,"Adjusted accuracy (%)",7.2,rot=90)
    txt(L0+49.2,bot+7.75,"Stem length (characters)",7.18)
  }

  # ---- 面板 c：七个题干长度处的标准化准确率热图 ----
  draw_c <- function() {
    h <- helpers(OX["c"],OY["c"])
    txt <- h$txt; boxx <- h$boxx; hd <- h$hd
    fmt <- function(x)sprintf("%.2f",x)
    modelRows <- function(l,y) {
     boxx(l+.55,y,1.04,2.95,modelCols)
     txt(l+1.74,y,id,6.26,"left",mute,TRUE)
     txt(l+7.14,y,key,6.25,"left",ink)
    }
    rowdata <- function(top,dy){
     y <- top+((1:10)-.5)*dy
     boxx(L0+width/2,y[seq(2,10,2)],width,dy,stripe)
     modelRows(L0,y)
     y
    }
    pal <- colorRampPalette(c("#F7FAFF","#DEE9FA","#B9D2EF","#87ADDB","#416DA7","#1F4889","#092854"))(501)
    contrast <- function(hex){
     ch <- col2rgb(hex)/255
     ch <- ifelse(ch<=.04045,ch/12.92,((ch+.055)/1.055)^2.4)
     ifelse(drop(c(.2126,.7152,.0722)%*%ch)<.179,"white","black")
    }
    h <- 6.45
    hd(L0,h,"c","Adjusted accuracy by stem length (%)")
    txt(L0+.38,h+5.85,"Stem length (characters)",6.7,"left",mute)
    sx <- seq(L0+55,L0+78,length.out=101)
    boxx(sx,h+5.8,.26,2.15,pal[seq(1,501,5)])
    txt(min(sx)-1.06,h+5.8,"0",6.25,"right",mute)
    txt(max(sx)+1.06,h+5.8,"100%",6.25,"left",mute)
    dy <- 5.08; top <- h+14.8; y <- rowdata(top,dy)
    th <- top-2.8
    txt(L0+.38,th,"Model",6.7,"left",mute,TRUE)
    cell <- (width-28.1)/7
    x <- L0+28.1+cell*((1:7)-.5)
    txt(x,th,repL,6.55,co=mute,b=TRUE)
    for(j in seq_along(repL)){
     fill <- pal[1+round(heat[,j]*5)]
     boxx(x[j],y,cell,dy,fill,white,.78)
     txt(x[j],y,fmt(heat[,j]),6.37,co=contrast(fill))
    }
  }

  # ---- 面板 d：题干增加 100 个字符的预测变化（森林图） ----
  draw_d <- function() {
    h <- helpers(OX["d"],OY["d"])
    txt <- h$txt; seg <- h$seg; boxx <- h$boxx; dot <- h$dot; hd <- h$hd
    pm <- function(x)sub("^-","−",sprintf("%+.2f",x))
    fp <- function(x)ifelse(x<.001,"<0.001",sprintf("%.3f",x))
    modelRows <- function(l,y) {
     boxx(l+.55,y,1.04,2.95,modelCols)
     txt(l+1.74,y,id,6.26,"left",mute,TRUE)
     txt(l+7.14,y,key,6.25,"left",ink)
    }
    rowdata <- function(top,dy){
     y <- top+((1:10)-.5)*dy
     boxx(L0+width/2,y[seq(2,10,2)],width,dy,stripe)
     modelRows(L0,y)
     y
    }
    forest <- function(dat,x0,x1,y,dy,limits,marks,col){
     X <- function(v)x0+diff(c(x0,x1))*(v-limits[1])/diff(limits)
     top <- min(y)-dy/2; bot <- max(y)+dy/2
     seg(X(marks),top,X(marks),bot,gridcol,.68)
     seg(X(0),top,X(0),bot,"#425974",1.05,2)
     seg(x0,bot,x1,bot,mute,.75)
     txt(X(marks),bot+3.1,sub("^-","−",as.character(marks)),6.1,co=mute)
     seg(X(dat$lo),y,X(dat$hi),y,col,1.34)
     for(v in list(dat$lo,dat$hi))seg(X(v),y-.68,X(v),y+.68,col,1.02)
     dot(X(dat$est),y,col,2.1,21,white,.5)
    }
    ciText <- function(dat)paste0("(",pm(dat$lo),", ",pm(dat$hi),")")
    pval <- function(l,y,dat){
     txt(l+width-.28,y,fp(dat$BH),6.27,"right",ifelse(dat$BH<.05,"#873F12",ink),dat$BH<.05)
    }
    h <- 6.45
    hd(L0,h,"d","Adjusted change per 100 characters")
    txt(L0+.38,h+5.85,paste0("Model × length interaction   P = ",fp(lrt[2,"Pr(>Chisq)"])),6.7,"left",mute)
    dy <- 5.08; top <- h+14.8; y <- rowdata(top,dy)
    th <- top-2.8
    txt(L0+.38,th,"Model",6.7,"left",mute,TRUE)
    txt(L0+41.4,th,"Change (pp)",6.35,co=mute,b=TRUE)
    txt(L0+67.95,th,"Change (95% CI)",6.38,co=mute,b=TRUE)
    txt(L0+width-.28,th,"BH P",6.38,"right",mute,TRUE)
    forest(ef,L0+28.65,L0+54.15,y,dy,c(-12,4),c(-12,-8,-4,0,4),blue)
    txt(L0+61.78,y,pm(ef$est),6.38,"right",ink,TRUE)
    txt(L0+62.37,y,ciText(ef),6.15,"left",mute)
    pval(L0,y,ef)
  }

  # ---- 面板 e：正负向题的模型准确率比较 ----
  draw_e <- function() {
    h <- helpers(OX["e"],OY["e"])
    txt <- h$txt; seg <- h$seg; boxx <- h$boxx; dot <- h$dot; hd <- h$hd
    fmt <- function(x)sprintf("%.2f",x)
    pm <- function(x)sub("^-","−",sprintf("%+.2f",x))
    fp <- function(x)ifelse(x<.001,"<0.001",sprintf("%.3f",x))
    modelRows <- function(l,y) {
     boxx(l+.55,y,1.04,2.95,modelCols)
     txt(l+1.74,y,id,6.26,"left",mute,TRUE)
     txt(l+7.14,y,key,6.25,"left",ink)
    }
    rowdata <- function(top,dy){
     y <- top+((1:10)-.5)*dy
     boxx(L0+width/2,y[seq(2,10,2)],width,dy,stripe)
     modelRows(L0,y)
     y
    }
    forest <- function(dat,x0,x1,y,dy,limits,marks,col){
     X <- function(v)x0+diff(c(x0,x1))*(v-limits[1])/diff(limits)
     top <- min(y)-dy/2; bot <- max(y)+dy/2
     seg(X(marks),top,X(marks),bot,gridcol,.68)
     seg(X(0),top,X(0),bot,"#425974",1.05,2)
     seg(x0,bot,x1,bot,mute,.75)
     txt(X(marks),bot+3.1,sub("^-","−",as.character(marks)),6.1,co=mute)
     seg(X(dat$lo),y,X(dat$hi),y,col,1.34)
     for(v in list(dat$lo,dat$hi))seg(X(v),y-.68,X(v),y+.68,col,1.02)
     dot(X(dat$est),y,col,2.1,21,white,.5)
    }
    ciText <- function(dat)paste0("(",pm(dat$lo),", ",pm(dat$hi),")")
    pval <- function(l,y,dat){
     txt(l+width-.28,y,fp(dat$BH),6.27,"right",ifelse(dat$BH<.05,"#873F12",ink),dat$BH<.05)
    }
    h <- 6.45
    hd(L0,h,"e","Accuracy by question polarity")
    txt(L0+.38,h+5.75,"Positive (n = 739)     ·     Negative (n = 436)",6.65,"left",mute)
    top <- h+15.4; dy <- 5.85; y <- rowdata(top,dy)
    th <- top-3.68
    txt(L0+.38,th,"Model",6.7,"left",mute,TRUE)
    head2 <- function(x,up,lo,co=mute,sz=6.22){
     txt(x,th-1.32,up,sz,co=co,b=TRUE)
     txt(x,th+1.32,lo,sz,co=co,b=TRUE)
    }
    head2(L0+32.12,"Positive","(%)",blue)
    head2(L0+42.65,"Negative","(%)",plum)
    head2(L0+56.25,"Difference","(pp)")
    head2(L0+72.62,"Difference","(95% CI)")
    txt(L0+width-.28,th,"BH P",6.28,"right",mute,TRUE)
    txt(L0+32.12,y,fmt(ep_e$pos),6.55,co=blue,b=TRUE)
    txt(L0+42.65,y,fmt(ep_e$neg),6.55,co=plum,b=TRUE)
    tmp <- ep_e;tmp$est <- tmp$diff
    forest(tmp,L0+48.6,L0+63.9,y,dy,c(-18,12),c(-15,0,10),contrastInk)
    txt(L0+72.62,y-1.24,pm(tmp$est),6.4,co=ink,b=TRUE)
    txt(L0+72.62,y+1.24,ciText(tmp),5.95,co=mute)
    pval(L0,y,ep_e)
    txt(L0+.38,top+10*dy+3.1,"Difference = negative minus positive",6.25,"left",mute)
  }

  # ---- 面板 f：正负向题间的模型名次变化 ----
  draw_f <- function() {
    h <- helpers(OX["f"],OY["f"])
    txt <- h$txt; seg <- h$seg; boxx <- h$boxx; hd <- h$hd
    fp <- function(x)ifelse(x<.001,"<0.001",sprintf("%.3f",x))
    modelRows <- function(l,y) {
     boxx(l+.55,y,1.04,2.95,modelCols)
     txt(l+1.74,y,id,6.26,"left",mute,TRUE)
     txt(l+7.14,y,key,6.25,"left",ink)
    }
    rowdata <- function(top,dy){
     y <- top+((1:10)-.5)*dy
     boxx(L0+width/2,y[seq(2,10,2)],width,dy,stripe)
     modelRows(L0,y)
     y
    }
    h <- 6.45
    hd(L0,h,"f","Model ranks by question polarity")
    txt(L0+.38,h+5.75,paste0("Spearman ρ = ",sprintf("%.3f",rho),"     P ",if(prho<.001)"< 0.001" else paste0("= ",fp(prho))),6.65,"left",mute)
    txt(L0+width-.25,h+5.75,"Rank 1 = highest accuracy",6.45,"right",mute)
    top <- h+15.4; dy <- 5.85; y <- rowdata(top,dy)
    th <- top-3.68
    txt(L0+.38,th,"Model",6.7,"left",mute,TRUE)
    head2 <- function(x,up,lo,co=mute,sz=6.22){
     txt(x,th-1.32,up,sz,co=co,b=TRUE)
     txt(x,th+1.32,lo,sz,co=co,b=TRUE)
    }
    # The rank is a measured quantity. Model IDs and row positions never change.
    head2(L0+36.45,"Positive","rank",blue,6.4)
    head2(L0+57,"Negative","rank",plum,6.4)
    head2(L0+77.55,"Rank","change",mute,6.4)
    txt(L0+36.45,y,ep_f$r1,7.4,co=blue,b=TRUE)
    txt(L0+57,y,ep_f$r2,7.4,co=plum,b=TRUE)
    seg(L0+41,y,L0+52.45,y,"#69809B",.83)
    seg(L0+51.55,y-.76,L0+52.45,y,"#69809B",.83)
    seg(L0+51.55,y+.76,L0+52.45,y,"#69809B",.83)
    change <- ep_f$r1-ep_f$r2
    for(i in 1:10){
     u <- change[i]
     if(u==0){txt(L0+77.55,y[i],"0",7.15,co=mute);next}
     cc <- if(u>0)contrastInk else plum
     xx <- L0+75.8; tip <- y[i]-sign(u)*1.13; tail <- y[i]+sign(u)*1.13
     seg(xx,tail,xx,tip,cc,1.14)
     seg(xx,tip,xx+c(-.8,.8),tip+sign(u)*.92,cc,1.14)
     txt(L0+79.1,y[i],abs(u),7.2,co=cc,b=TRUE)
    }
  }

  draw <- function() {
    grid.newpage()
    draw_a()
    draw_b()
    draw_c()
    draw_d()
    draw_e()
    draw_f()
    helpers(0,0)$txt(W-4.28, 251.25, "BH P = Benjamini–Hochberg adjusted P    ·    pp = percentage points",
                     6.3, "right", mute)
    grid.text("Figure 4", mm(W/2), mm(5.1),
              gp=gpar(fontfamily=font, fontsize=10.15, fontface="bold", col="#182D40"))
  }

  # 分别关闭本脚本打开的绘图设备，不改变工作目录。
  render <- function(path) {
    w <- W/25.4
    h <- H/25.4
    if (use_quartz) {
      quartz(type = "pdf", file = paste0(path, ".pdf"), width = w, height = h,
             family = font, bg = "white")
    } else {
      cairo_pdf(paste0(path, ".pdf"), width = w, height = h, family = font, bg = "white")
    }
    tryCatch(draw(), finally = invisible(dev.off()))
    ragg::agg_tiff(paste0(path, ".tiff"), width = w, height = h, units = "in",
                   res = 600, compression = "lzw", background = "white")
    tryCatch(draw(), finally = invisible(dev.off()))
  }
  render(file.path(out, "Figure_4"))
  message("Wrote Figure_4.pdf and .tiff")
}
