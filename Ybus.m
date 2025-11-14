clc;
clear;
ldata=[
       1 2 0.05 0.15 1 0.04;
       1 3 0.1 0.3 1 0.06;
       2 3 0.15 0.45 0.988 0;
       2 4 0.1 0.3 0.957 0;
       3 4 0.05 0.15 1 0.02
      ];
fb=ldata(:,1);
tb=ldata(:,2);
r=ldata(:,3);
x=ldata(:,4);
a=ldata(:,5);
sh=ldata(:,6);
z=r+1i*x;
y=1./z;
sh=1i*sh;
nbranch=length(tb);
nbus=max(max(fb),max(tb));
ybus=zeros(nbus,nbus);
for k=1:nbranch
    ybus(fb(k),tb(k))=-y(k)/a(k);
    ybus(tb(k),fb(k))=ybus(fb(k),tb(k));
end
for m=1:nbus
    for n=1:nbranch
        if fb(n)==m
            ybus(m,m)=ybus(m,m)+(y(n)/a(n)^2)+(sh(n)/2);
        elseif tb(n)==m
            ybus(m,m)=ybus(m,m)+(y(n)/a(n)^2)+(sh(n)/2);
        end
    end
end
disp(ybus)