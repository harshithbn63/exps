clc;
clear all;

n = 2;                 
Pd = 231.25;            
alpha = [0.20 0.25];    
beta = [40 30];         

lamda = 20;
eps = 1;                
deltalamda = 0.25;      

Pgmax = [125 125];
Pgmin = [20 20];

Pg = 100*ones(n,1);    

max_iter = 1000;        
iter = 0;

while abs(sum(Pg) - Pd) > eps && iter < max_iter
    iter = iter + 1;
    
    for i = 1:n
        Pg(i) = (lamda - beta(i)) / alpha(i);
        
        if Pg(i) > Pgmax(i)
            Pg(i) = Pgmax(i);
        elseif Pg(i) < Pgmin(i)
            Pg(i) = Pgmin(i);
        end
    end
    if sum(Pg) < Pd
        lamda = lamda + deltalamda;
    else
        lamda = lamda - deltalamda;
    end
end

disp('The final value of Lambda is:');
disp(lamda);

disp('The distribution of load shared by two units is:');
disp(Pg);
disp('Sum of generated power:');
disp(sum(Pg));
