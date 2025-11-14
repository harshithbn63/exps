clc;
clear all;
n = 2;                 
Pd = 237.04;            
alpha = [0.020 0.04];   
beta = [16 20];         
lamda = 20;
eps = 1;
deltalamda = 0.25;
Pgmax = [200 200];
Pgmin = [0 0];
B = [0.0010 0;
     0      0];
noofiter = 0;
PL = 0;
Pg = zeros(n,1);
while abs(sum(Pg) - Pd - PL) > eps
    for i = 1:n
        sigma = B(i,:) * Pg - B(i,i) * Pg(i);
        Pg(i) = (1 - beta(i) / (lamda - 2 * sigma)) / (alpha(i) / lamda + 2 * B(i,i));
        if Pg(i) > Pgmax(i)
            Pg(i) = Pgmax(i);
        end
        if Pg(i) < Pgmin(i)
            Pg(i) = Pgmin(i);
        end
    end
    PL = Pg' * B * Pg;
    if (sum(Pg) - Pd - PL) < 0
        lamda = lamda + deltalamda;
    else
        lamda = lamda - deltalamda;
    end
    noofiter = noofiter + 1;
end
disp('Number of iterations:');
disp(noofiter);
disp('Final value of lambda:');
disp(lamda);
disp('Optimal generation including penalty factors:');
disp(Pg);
disp('Transmission losses (PL):');
disp(PL);