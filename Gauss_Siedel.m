clc; 
clear all;
busdata = [1   0   1.05  0    0     0     0     0     0    0;  
           2   1   1.00  0    0     0     0.45  0.22  0    0;  
           3   1   1.00  0    0     0    -0.98  0.40  0    0;   
           4   1   1.00  0    0     0     0.32 -0.15  0    0;   ];
linedata = [
    1 2 0.045 0.13   1.000 0.04;
    1 3 0.20  0.32   1.000 0.03;
    2 3 0.15  0.45   0.945 0.00;
    2 4 0.20  0.32   0.986 0.00;
    3 4 0.045 0.13   1.000 0.015;
];
baseMVA = 100;
nbus   = size(busdata,1);
bType  = busdata(:,2);
V      = busdata(:,3).*exp(1j*busdata(:,4)*pi/180);
Pgen   = busdata(:,5)/baseMVA;
Qgen   = busdata(:,6)/baseMVA;
Pload  = busdata(:,7)/baseMVA;
Qload  = busdata(:,8)/baseMVA;
Psp = Pgen - Pload;
Qsp = Qgen - Qload;
fb = linedata(:,1); tb = linedata(:,2);
r = linedata(:,3); x = linedata(:,4);
tap = linedata(:,5); sh = linedata(:,6);
z = r + 1j*x; y = 1./z; sh = 1j*sh;
Y = zeros(nbus,nbus);
for k=1:length(fb)
    Y(fb(k),tb(k)) = Y(fb(k),tb(k)) - y(k)/tap(k);
    Y(tb(k),fb(k)) = Y(fb(k),tb(k));
end
for m=1:nbus
    for n=1:length(fb)
        if fb(n)==m
            Y(m,m) = Y(m,m) + y(n)/(tap(n)^2) + sh(n)/2;
        elseif tb(n)==m
            Y(m,m) = Y(m,m) + y(n) + sh(n)/2;
        end
    end
end
maxIter = 100;
tol = 1e-4;
Vhist = V;
for iter = 1:maxIter
    Vold = V;
    for i = 1:nbus
        if bType(i) == 0 
            continue
        end
        Pi = Psp(i); Qi = Qsp(i);
        sumYV = 0;
        for j = 1:nbus
            if j ~= i
                sumYV = sumYV + Y(i,j)*V(j);
            end
        end
        V(i) = (1/Y(i,i)) * ( (Pi - 1j*Qi)/conj(V(i)) - sumYV );
    end
    Vhist(:,end+1) = V;
    if max(abs(V - Vold)) < tol
        break
    end
end
disp(['Number of iterations = ', num2str(iter)]);
disp('Final Bus Voltages:');
for i = 1:nbus
    fprintf('Bus %d: |V| = %.4f pu, Angle = %.2f deg\n', ...
        i, abs(V(i)), rad2deg(angle(V(i))));
end
