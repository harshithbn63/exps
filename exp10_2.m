rho=1.225;
R=40;
A=pi*R^2;
Cp=0.4;
v=0:1:25;
v_ci=3;
v_r=12;v_co=25;
P_rated=0.5*rho*A*Cp*(v_r^3)/1000;
P_turbine=zeros(size(v));
for i=1:length(v)
    if v(i)<v_ci
        P_turbine(i)=0;
    elseif v(i)>=v_ci&&v(i)<=v_r
        P_turbine(i)=0.5*rho*A*Cp*(v(i)^3)/1000;
    elseif v(i)>v_r&&v(i)<=v_co
        P_turbine(i)=P_rated;
    else
        P_turbine(i)=0;
    end
end
plot(v,P_turbine,'r','LineWidth',2);
hold on;
plot(v,P_wind,'b--','LineWidth',1.5);
xlabel('Wind speed(m/s)');
ylabel('Power (kW)');
legend('Turbine Output Power','Power in wind');
title('Wind Turbine Power curve(Cut-in,Rated,Cut-out Behavior)');
grid on;