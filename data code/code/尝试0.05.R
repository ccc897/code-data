rm(list=ls())

#读取相关的R包
library("MTS")
library("MASS")
library("plyr")
library("abind")
library("dplyr")
library("rugarch")
library("rmgarch")
library("parallel")
library("stargazer")
library("lubridate")
library("RColorBrewer")
library("WeightedPortTest")
library("moments")
library("ConnectednessApproach")
library("vars")
library("quantreg")
#调取相关的函数
source("C:/Users/waldeinsamkeit/Desktop/论文/毕业论文/基于分位数的TVP-VAR模型/fuctions.R")

##导入、读取数据
path <- "C:/Users/waldeinsamkeit/Desktop/论文/毕业论文/最终波动率数据.csv" # 数据文件路径
output_path <- "C:/Users/waldeinsamkeit/Desktop/论文/毕业论文/尝试/"  # 设置文件存储路径
DATA<- read.csv(path, fileEncoding = "GBK")  #设置编码格式
date = as.Date(as.character(DATA[,1])) #将第一列设置为日期
Y=DATA[,-1] #将其他列的数据存储到Y中
k = ncol(Y) #Y的列数
NAMES=colnames(Y) #Y的所有变量的名称 

##估计静态溢出矩阵
#设置相关参数
data = Y; Y=data; X_st = Y; X = X_st
VARselect(Y,lag.max = "4")
lag_selection <- VARselect(Y, lag.max = 4)  # 获取滞后阶数选择结果
nlag <- lag_selection$selection["AIC(n)"]  # 提取 AIC 的选择结果
print(nlag) #打印选择的滞后阶数
nfore = 10  ##nfore为预测步长
##时变参数估计
#参数设置
nfac = 0
t = dim(Y)[1]    #时间序列的长度（天数）
n = dim(X)[2]    #提取因子的列数
p = dim(Y)[2]    #宏观时间序列的数量
q = n + p        
r = nfac + p      
m = nlag*(r^2)   #VAR模型中参数的数量
kk = nlag*r          
FPC = as.matrix(Y) #将Y转换成矩阵
YX = cbind(Y, X_st) #合并
LPC = matrix(NA, nrow=n, ncol=nfac) #初始化一个因子负载矩阵
space =300  #样本空间的大小
tsample = space
coef1 = array(NA, c(kk,kk,t)) #初始化空的系数数组
l_1 = 0.96       #测量误差方差的衰减因子
l_2 = 0.96       #因子误差方差的衰减因子
l_3 = 0.96       #负载误差方差的衰减因子
l_4 = 0.96       #VAR系数误差的衰减因子
y_true = 0       #真实值的初始设定

##估计QVAR模型
vars = QVAR(Y,p=nlag,tau=0.05) #设定分位数
varcoef=vars$B     #提取QVAR模型估计出的回归系数
SIGMA_OLS=vars$Q   #提取QVAR模型估计的协方差矩阵
Q_OLS=var(FPC)     #计算FPC（主成分分析或因子载荷矩阵）序列的方差
b_prior = varcoef  #将回归系数赋值给b_prior

##先验估计
#因子的初始条件
factor_0.mean = matrix(0, nrow=kk, ncol=1)
factor_0.var = 0.30*diag(k)
#lambda_t的初始条件
lambda_0.mean = matrix(0,q,r)
lambda_0.var = diag(r)
#beta_t的初始条件
Vb_prior = 0.30*diag(r*r)
beta_0.mean = b_prior
beta_0.var = Vb_prior
#协方差矩阵的初始条件
V_0 = SIGMA_OLS; Q_0 = Q_OLS
#将所有衰减因子组合成一个向量
l = c(l_1, l_2, l_3, l_4)
#卡尔曼滤波器的估计
KFSp1 = KFS_parameters(as.matrix(Y),l,nlag,beta_0.mean,beta_0.var,Q_0)
Qpreerm1 = KFSp1$Q_t
coefpreerm1 = coef1 = KFSp1$beta_t

##动态溢出指数计算
#初始化参数
t = nrow(Y)
total = matrix(NA, ncol=1, nrow=t)  #用来存储总溢出指数
gfevd = ct = npso = array(NA, c(k, k, t))
net = to = from = matrix(NA, ncol=k, nrow=t)
CV = array(NA, c(k, k, nrow(data)))
colnames(gfevd)=rownames(gfevd)=colnames(Y)
#循环计算动态溢出指数
for (i in 1:t){
  gfevd[,,i] = GFEVD(Phi=coefpreerm1[1:k,1:(nlag*k),i], Sigma=Qpreerm1[,,i], n.ahead=nfore, standardize=TRUE,normalize=TRUE)$GFEVD
  CV[,,i] = gfevd[,,i]
  dca = DCA(gfevd[,,i])
  ct[,,i] = dca$CT
  to[i,] = dca$TO
  from[i,] = dca$FROM
  net[i,] = dca$NET
  npso[,,i] = dca$NPSO
  total[i,] = dca$TCI
  if (i%%100==0) print(paste0(round(100*i/t,2),"%"))
}
#计算并整理净溢出对
nps = array(NA,c(t,k/2*(k-1)))
colnames(nps) = 1:ncol(nps)
jk = 1
for (i in 1:k) {
  for (j in 1:k) {
    if (i<=j) {
      next
    } else {
      nps[,jk] = npso[j,i,]
      colnames(nps)[jk] = paste0(colnames(Y)[i],"-",colnames(Y)[j])
      jk = jk + 1
    }
  }
}
##导出结果
total_with_date <- cbind(date, total)
write.csv(total, file = paste0(output_path, "0.05total.csv"), row.names = TRUE, quote = FALSE)  # 总溢出指数
write.csv(to, file = paste0(output_path, "0.05to.csv"), row.names = TRUE, quote = FALSE)  # 溢出指数
write.csv(from, file = paste0(output_path, "0.05from.csv"), row.names = TRUE, quote = FALSE)  # 溢入指数
write.csv(net, file = paste0(output_path, "0.05net.csv"), row.names = TRUE, quote = FALSE)  # 净溢出指数
write.csv(nps, file = paste0(output_path, "0.05nps.csv"), row.names = TRUE, quote = FALSE)  # 两两配对净溢出指数

##画图
#总溢出
par(mfrow = c(1,1), oma = c(0,1,0,0) + 0.05, mar = c(1,1,1,1) + .05, mgp = c(0, 0.1, 0))
plot(date,total, type="l",xaxs="i",col="grey20", las=1, main="",ylab="",ylim=c(floor(min(total)),ceiling(max(total))),yaxs="i",xlab="",tck=0.01)
grid(NA,NULL,lty=1)
polygon(c(date,rev(date)),c(c(rep(0,nrow(total))),rev(total)),col="grey20", border="grey20")
box()

#净溢出NET指数
par(mfrow = c(ceiling(k/2), 2), oma = c(0, 1, 0, 0) + 0.05, mar = c(1, 1, 1, 1) + 0.05, mgp = c(0, 0.1, 0))
for (i in 1:k) {
  # 设置横纵坐标范围
  plot(date, net[, i], 
       xlab = "", ylab = "", type = "l", 
       xaxs = "i", col = "grey20", las = 1, 
       main = paste("NET", colnames(Y)[i]), 
       xlim = c(min(date), max(date)),  # 横坐标范围
       ylim = c(floor(min(net[, i])), ceiling(max(net[, i]))),  # 纵坐标范围
       tck = 0.01, yaxs = "i", cex.axis = 2, cex.main = 2)  # 添加 cex.main 参数增大标题大小
  polygon(c(date, rev(date)), c(rep(0, length(date)), rev(net[, i])), col = "grey20", border = "grey20")
  box()
}
for (i in 1:k) {
  png(filename = paste0(output_path, "NET_", colnames(Y)[i], ".png"), width = 800, height = 600)
  plot(date, net[, i], 
       xlab = "", ylab = "", type = "l", 
       xaxs = "i", col = "grey20", las = 1, 
       main = paste("NET", colnames(Y)[i]), 
       xlim = c(min(date), max(date)),  # 横坐标范围
       ylim = c(floor(min(net[, i])), ceiling(max(net[, i]))),  # 纵坐标范围
       tck = 0.01, yaxs = "i", cex.axis = 2, cex.main = 2)  # 添加 cex.main 参数增大标题大小
  polygon(c(date, rev(date)), c(rep(0, length(date)), rev(net[, i])), col = "skyblue1", border = "skyblue1")
  box()
  dev.off()
}

