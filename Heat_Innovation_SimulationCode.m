
clc; clear all;

% Outer radii in cm (converted to meters)
r_out_cm = [1.12, 1.26, 1.61, 1.93, 2.12, 2.43, 2.62];
r_out = r_out_cm ./ 100;

r_in = 0.008;      % Inner radius (m)
T_inf = 29;        % Ambient temperature (°C)
L = 0.1;           % Length of rod (m)
K = 0.25;          % Thermal conductivity of Teflon insulation (W/m·K)
k_air = 0.026;     % Thermal conductivity of air (W/m·K)

% Surface temperatures
T_s = [145.7, 144.2, 147.1, 140.6, 147.2, 141.1, 142.8];  % °C
T2 = [143.5, 141.9, 144.6, 138.5, 145.3, 139.1, 140.2];
T3 = [128.4, 117.3, 106.1, 99.3, 92.6, 86.2, 81.4];       % °C

% Interpolated and extrapolated radii 
r_ext = linspace(min(r_out), 0.03, 300);  % up to 4.0 cm

% Interpolate and extrapolate T3 
T3_interp = interp1(r_out, T3, r_ext, 'pchip', 'extrap');

figure(1); 
hold on;
plot(r_out, T3, '-o'); 
xlabel("Outer radius (m)"); 
ylabel("Temperature (°C)"); 
title("T3 vs r");

% Given parameters
Q = 12.8;             % Heat supplied (W)
v = 1.56e-5;          % Kinematic viscosity of air (m²/s)
alpha = 2.2e-5;       % Thermal diffusivity of air (m²/s)
g = 9.81;             % Gravity (m/s²)
Pr = v / alpha;       % Prandtl number for air

% Preallocate
h = zeros(size(r_out));
T3_theor = zeros(size(r_out));
R_cond= zeros(size(r_out));
R_conv= zeros(size(r_out));
R_total= zeros(size(r_out));
D = zeros(size(T3_interp));
Gr = zeros(size(T3_interp));
Ra = zeros(size(T3_interp));
Nu = zeros(size(T3_interp));
h_theoretical= zeros(size(T3_interp));
R_conv_theoretical= zeros(size(r_out));
R_total_theor=zeros(size(r_out));
R_cond_theor=zeros(size(r_out));

for i = 1:length(r_out)
    % Calculate convective h from experiment
    h(i) = Q ./ ((2 * pi * r_out(i) .*L.*(T3(i) - T_inf)));

    % Theoretical T3 based on conduction + convection
    T3_theor(i) = (T_s(i) + ((h(i) / K) * r_out(i) * log(r_out(i) / r_in) * T_inf)) / ...
                  (1 + ((h(i) / K) * r_out(i) * log(r_out(i) / r_in)));

    % Conductive Resistance
    R_cond(i)= (log(r_out(i)/r_in))./(2*pi*K*L); 
     
    %Convective Resistance
    R_conv(i)=1./(h(i)*2*pi*r_out(i)*L);

    %Total Resistance
    R_total(i)=R_conv(i)+ R_cond(i);

    %Convective Resistance Theoretical
    R_cond_theor(i)=(T_s(i)-T3_theor(i))./Q;

    %Convective Resistance Theoretical
    R_conv_theoretical(i)=(T3_theor(i)-T_inf)./Q;

    %Total Resistance Theoretical
    R_total_theor(i)=R_cond_theor(i) + R_conv_theoretical(i);

end



for i=1:length(T3_interp)
    % Outer diameter
    D(i) = 2 * r_ext(i);

    % Average temperature in Kelvin
    T_film_K = ((T3_interp(i) + T_inf) / 2) + 273.15;

    % Thermal expansion coefficient
    beta = 1 / T_film_K;

    % Grashof number
    Gr(i) = (g * beta * (T3_interp(i) - T_inf) * D(i)^3) / (v^2);
    
    %Rayleigh number
    Ra(i)= Gr(i)*Pr;

   %Nusselt nyumber
   if(Ra(i)>=1e+04 && Ra(i)<1e+09)
       Nu(i)=0.53*(Ra(i)^(1/4));  %for laminar region
   end
   if(Ra(i)>1e+09 && Ra(i)<1e+12)
       Nu(i)=0.13*(Ra(i)^(1/3));  %for turbulent region
   end

    % Theoretical convection heat tansfer coefficient
    h_theoretical(i)= (Nu(i)*k_air)/D(i);


end


% Plot theoretical T3
plot(r_out,T3_theor, '--', 'DisplayName', 'Theoretical T3');
legend('Experimental T3', 'Theoretical T3');

%T1 vs r
figure(2)
plot(r_out, T_s, '-o');
xlabel('Outer radius (m)');
ylabel('Surface Temperature of rod under insulation(C)');
title('Surface Temperature of rod under insulation(C) vs outer radius');
ylim([0,155]);  % Add some padding above max for visibility
grid on;
 
%T2 vs r
figure(3)
plot(r_out, T2, '-o');
xlabel('Outer radius (m)');
ylabel('T2');
title('Surface Temperature of other end of rod under insulation(C) vs outer radius');
ylim([0,155]);  % Add some padding above max for visibility
grid on;


%Resistance plot
p=polyfit(r_out,R_total,4);
r_fit = linspace(min(r_out), max(r_out), 200);
R_fit = polyval(p, r_fit);

figure(4);
hold on;
plot(r_out,R_cond,'-o', 'LineWidth', 1.5, 'MarkerSize', 6)
plot(r_out,R_conv,'-o', 'LineWidth', 1.5, 'MarkerSize', 6)
scatter(r_out, R_total,'blue','filled');
plot(r_fit, R_fit,'black','LineWidth', 1.5, 'MarkerSize', 6)
xlabel("Outer radius(m)");
ylabel("Resistance(K/W)");
title("Resistance vs Outer radius");


%Plotting experimental h and calculated h
figure(5);
hold on;
plot(r_out, h,'-o','LineWidth',1.5);
plot(r_ext,h_theoretical,'--','LineWidth',1.5);
legend("Experimental h","Theoretical h");
title("Experimental vs Theoretical Convective heat transfer coefficient comparison ");
xlabel("Outer radius(m)");
ylabel("Convective heat transfer coefficient(W/m2K)");


%Comparing total experimental and theoretical resistances
figure(6)
hold on;
scatter(r_out, R_total,'blue','filled');
plot(r_fit, R_fit,'black','LineWidth', 1.5, 'MarkerSize', 6)
xlabel("Outer radius(m)");
ylabel("Total Resistance(K/W)");
title("Total Resistance vs Outer radius");
scatter(r_out, R_total_theor,'filled');
p1=polyfit(r_out,R_total_theor,4);
r1_fit = linspace(min(r_out), max(r_out), 200);
R1_fit = polyval(p1, r_fit);
plot(r1_fit,R1_fit,'--','LineWidth',1.5);
legend("Total resistance data","Total resistance fit","Theoretical Total resistance data","Theoretical total resistance fit");
