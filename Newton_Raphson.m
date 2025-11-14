clc;
clear all;
y= [3-8.95*1j     -2+6*1j             -1+3*1j               0  
    -2+6*1j        3.774-11.306*1j    -0.674+2.024*1j   -1.044+3.134*1j 
    -1+3*1j       -0.674+2.024*1j     3.666-10.96*1j    -2+6*1j 
     0            -1.044+3.134*1j    -2+6*1j            3-8.99*1j]; 
ymag=abs(y);
theta=angle(y);
busdata=[1 1.05 0    0     0 
         2 1.00 0    0.45  0.22 
         3 1.00 0   -0.98  0.40 
         4 1.00 0    0.32 -0.15]; 
busno=busdata(:,1);
vmag=busdata(:,2);
delta=busdata(:,3);
psh=busdata(:,4);
qsh=busdata(:,5);
nbus=max(busno);
iteration=0;
tolerance=1;

while(tolerance>1e-3 && iteration<20)
    iteration=iteration+1;
    pcal=zeros(nbus,1);
    qcal=zeros(nbus,1);
    for i=1:nbus
        for j=1:nbus
            pcal(i)=pcal(i)+vmag(i)*vmag(j)*ymag(i,j)*cos(delta(i)-delta(j)-theta(i,j));
            qcal(i)=qcal(i)+vmag(i)*vmag(j)*ymag(i,j)*sin(delta(i)-delta(j)-theta(i,j));
        end
    end
    dp=psh-pcal;
    dq=qsh-qcal;
    m=[dp(2:nbus); dq(2:nbus)]; 
    tolerance=max(abs(m));
    J1=zeros(nbus-1,nbus-1);
    J2=zeros(nbus-1,nbus-1);
    J3=zeros(nbus-1,nbus-1);
    J4=zeros(nbus-1,nbus-1);
    for i=2:nbus
        for j=2:nbus
            if i==j
                for k=1:nbus
                    J1(i-1,i-1)=J1(i-1,i-1)+vmag(i)*vmag(k)*ymag(i,k)*sin(delta(i)-delta(k)-theta(i,k));
                end
                J1(i-1,i-1)=J1(i-1,i-1)-vmag(i)^2*ymag(i,i)*sin(-theta(i,i));
                for k=1:nbus
                    J2(i-1,i-1)=J2(i-1,i-1)+vmag(k)*ymag(i,k)*cos(delta(i)-delta(k)-theta(i,k));
                end
                J2(i-1,i-1)=J2(i-1,i-1)+vmag(i)*ymag(i,i)*cos(-theta(i,i));
                for k=1:nbus
                    J3(i-1,i-1)=J3(i-1,i-1)-vmag(i)*vmag(k)*ymag(i,k)*cos(delta(i)-delta(k)-theta(i,k));
                end
                J3(i-1,i-1)=J3(i-1,i-1)+vmag(i)^2*ymag(i,i)*cos(-theta(i,i));
                for k=1:nbus
                    J4(i-1,i-1)=J4(i-1,i-1)+vmag(k)*ymag(i,k)*sin(delta(i)-delta(k)-theta(i,k));
                end
                J4(i-1,i-1)=J4(i-1,i-1)+vmag(i)*ymag(i,i)*sin(-theta(i,i));
            else
                J1(i-1,j-1)=vmag(i)*vmag(j)*ymag(i,j)*sin(delta(i)-delta(j)-theta(i,j));
                J2(i-1,j-1)=vmag(i)*ymag(i,j)*cos(delta(i)-delta(j)-theta(i,j));
                J3(i-1,j-1)=-vmag(i)*vmag(j)*ymag(i,j)*cos(delta(i)-delta(j)-theta(i,j));
                J4(i-1,j-1)=vmag(i)*ymag(i,j)*sin(delta(i)-delta(j)-theta(i,j));
            end
        end
    end
    J=[J1 J2; J3 J4];
    dx=J\m;   
    deldelta=dx(1:nbus-1);
    delvmag=dx(nbus:end);
    delta(2:nbus)=delta(2:nbus)+deldelta;
    vmag(2:nbus)=vmag(2:nbus)+delvmag;
    fprintf('\nIteration %d: Tolerance = %.6f',iteration,tolerance);
end
fprintf('\n\n--- Final Solution ---\n');
for i=1:nbus
    fprintf('Bus %d: |V| = %.4f ∠ %.4f rad\n',i,vmag(i),delta(i));
end
