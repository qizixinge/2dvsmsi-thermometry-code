function [sl,mc,R] = common_fit(Y,X)
% Per-ROI slopes (sl), common slope with ROI-specific intercepts (mc) and the common-slope residuals (R, n x K).
n=size(Y,1); K=size(Y,2); sl=zeros(1,K); num=0; den=0;
for k=1:K
    xb=mean(X(:,k)); yb=mean(Y(:,k));
    sl(k)=sum((X(:,k)-xb).*(Y(:,k)-yb))/sum((X(:,k)-xb).^2);
    num=num+sum((X(:,k)-xb).*(Y(:,k)-yb)); den=den+sum((X(:,k)-xb).^2);
end
mc=num/den; R=zeros(n,K);
for k=1:K
    R(:,k)=(Y(:,k)-mean(Y(:,k)))-mc*(X(:,k)-mean(X(:,k)));
end
end
