% Thermal calculator

% now used for Inholland satellite example

nodes = 8;  % number of nodes
orbits= 20; % number of orbit until repeatable temperatures are reached

% node  1 = External surface
%       :
% node  6 = External surface
% node  7 = Instrument internal
% node  8 = Space node

% initialisaton of variable (most of not really necessary)
%
F=zeros(nodes);            % viewfactor matrix
B=zeros(nodes);            % Gebhart matrix
A=ones(nodes,1);           % Surface area vector
epso=ones(nodes,1);        % Exteral epsilon vector
epsi=ones(nodes,1);        % Internal epsilon vector
alpo=ones(nodes,1);        % Exteral alpha vector
MC=ones(nodes,1);          % Heat capacity vector
T_const=zeros(nodes,1);    % 0 for free temp, 1 for fixed temp
P_int=zeros(nodes,1);      % Internal heat dissipation vector
C=zeros(nodes);            % conduction matrix initialisation
T_initial=ones(nodes,1);   % Initial temperature initialisation
normal_start=[0;0;1];      % Normal vector of equatorial orbit (hard coded)
nrm=ones(3,1);             % Normal vector orbit with inclination
normal=ones(3,1);          % Normal vector of orbit (after LTAN rotation)
sun_vector=[-1;0;0];        % Starting sun vector (declination not yet in)

% orbit input parameters
inclination=98;  % inclination (degrees)
H=765.6;         % Satellite in km
declination = 2.147; % solar declination (degrees)
solar=1367; % flux in W/m2 (nom 1367, min 1322, max 1414 W/m2, dep. season)
albedo=0.306; % albedo reflection factor varies 0.2-0.4 dep. on clouds/ice
Tearth=255; % in Kelvin at epsilon = 1, can vary slightly day/night
R=6371;     % Earth radius in km, sometimes equatorial radius of 6378 km
LTDN = 14.0;% local time Descending node in hours (0-24)
% if LTAN is input value then adjust code below (or comment out)
LTAN = LTDN + 12;
if LTAN > 24
    LTAN = LTAN - 24;
end
% if LTAN is input you can exchange LTDN <-> LTAN

% derived orbital parameters
incl=inclination*(pi/180); % inclination (rad)
decl=declination*(pi/180); % solar declination (rad)
% orbit time caluation (depending on altitude)
t_orbit=sqrt((4*pi^2*((R+H)*1000)^3)/(3.986e14)); % orbit time [s]
t_end=orbits*t_orbit;  %simulation time (seconds) => orbit time x orbits

% Beta angle calculation from inclination, LTDN(/LTAN) and solar declination
%
% calculation of orbit time angle omega (called "ohm")
ohm = (2*pi)*(LTAN/24);  % orbit time in radians
% start with equatorial orbit to correct inclination (normal vector (0,0,1)
nrm=[0;-sin(incl);cos(incl)]; % Normal including inclination
normal=[nrm(1)*cos(ohm)-nrm(2)*sin(ohm);nrm(1)*sin(ohm)+nrm(2)*cos(ohm);nrm(3)];
% sun vector with declination
sun_vector=[sun_vector(1)*cos(decl);0;-sun_vector(1)*sin(decl)];
% calculate angle between orbit normal and sun vector via inproduct
inpr=dot(normal,sun_vector); % is cos(angle) if vectors are normalised
% beta angle = acos(inpr)-90 degrees.
% This is the angle between the sun vector and the orbit plane
beta=acos(inpr)-(0.5*pi);
beta_degr=beta*(180/pi)
% calculate viewfactors to earth
h=(R+H)/R;
VF_nadir=(1/h)^2;
xx=sqrt(h^2-1);
VF_limb=(1/pi)*(atan(1/xx)-xx/(h^2));
% for non-zero or perpendicular angles use more complex formulation
angle=30; % example angle w.r.t earth surface (i.e. sun pointing of zenith)
angle = angle * (pi/180); % conversion into radians
angle_star=acos(1/h); % critical angle
if angle > angle_star
    yy = -xx*cot(angle);
    zz = sin(angle)*sqrt(1-yy^2);
    VF_earth = (1/(pi*h^2))*(cos(angle)*acos(yy)-xx*zz)+(1/pi)*atan(zz/xx);
else
    VF_earth = cos(angle)/h^2;
end
%% For now the zero and perpendicular angles are considered below for a
%% nadir-pointing rectangular satellite
%% otherwise for all six sides the angle with the earth should be calulated
%% and filled in into the orbital flux calculation


% Calculation of eclipse times
%
% Beta angle is here given as 30 degrees, but calculatd above
%beta=30*pi/180; % calculated above. Uncomment if fixed value is to be used
beta_star=asin(1/h);
if abs(beta)>beta_star
    theta_eclipse=pi;
else
    theta_eclipse=pi-acos(sqrt(H^2+2*R*H)/((R+H)*cos(beta)));
end

%constants
Sigma=5.67e-8; %Stefan-Boltzmann constant  (W/m^2/K^4)

%input variables to be filled in

%---------------
%% Ti6Al4V struts to mount the instrument
Cstruts = 0.03;    % total combined conduction of 3 A-struts

%areas   (m^2)   (may not =0)
A(1:6)=0.25;      % surface area of body 1-6 (satellite panels)
A(7)=1.0;        % surface area of body 7 (=instrument)
A(8)=10;         % fictive surface for space (size is not important

%view factors
for i=3:6
    F(1,i)=0.125;
    F(2,i)=0.025;
    F(i,1)=0.125;
    F(i,2)=0.025;
    F(i,3)=0.05;
    F(3,i)=0.05;
    F(i,4)=0.05;
    F(4,i)=0.05;
    F(i,5)=0.05;
    F(5,i)=0.05;
    F(i,6)=0.05;
    F(i,i)=0.0;
    F(7,i)=0.175;
    F(i,7)=0.7;
end

    F(1,2)=0.1;
    F(2,1)=0.1;
    F(1,7)=0.4;
    F(2,7)=0.8;
    F(7,1)=0.2;
    F(7,2)=0.1;

%epsilons internal
epsi(1:6)=0.8;
epsi(7)=0.15;

% external optical properties
%
% assignment: Change these values so the instrument maximum temperature
%             is as close as possible to 293K (try within 0.1 K)
%             with a orbital variation of less than 0.1 K !
%             consider the most varying flux sides and how to shield them
%             (see material table below)
%
%          First number is material number
%          |   Second is percentage of this first material
%          |   |   | Last number is second material (remainder of area)
%          V   V   V
% select = [ 1, 100, 16;  % Zenith side = solar cells. Do not change this one!
%           16, 100, 13;  % Nadir side:  select this material
%           11, 100, 13;  % Flight side: select this material
%           16, 100, 13;  % Tail side:   select this material
%           20, 100, 13;  % Cold side:   select this material
%           13, 80, 20]; % Sun side:    select this material
select = [ 1, 100, 16;   % Zenith = solar cells (unchanged)
    21,  70, 19;   % Nadir:  70% Silver Teflon foil + 30% Kapton ITO foil
    11,  70, 13;   % Flight: 70% Teflon foil + 30% Surtec650
    3,  40,  7;   % Tail:   40% Aluminium VDA + 60% Silver
    5,  80,  7;   % Cold:   80% Copper + 20% Silver
    3,  30,  7];  % Sun:    30% Aluminium VDA + 70% Silver


% fill also in the thermal conduction from instrument to the cold side
% (this can help adjust the instrument temperature)
% (the lower this strap coupling, the warmer the instrument becomes
Cstrap = 0.05;  % Copper strap conduction in W/K
% and the Cpanel = panel-to-panel conduction
% (should be the same as in the first assignment, adjust)
Cpanel = 0.40; % in W/K
% 0.10 W/K is added here to take into account the conduction of the frame
%
% initial temperatures (K) of the nodes
% you can adjust these to reach repeatibility faster
T_initial(1)= 274.5;    % satellite  zenith side start temperature
T_initial(2)= 271.5;    % satellite  nadir side  start temperature
T_initial(3)= 269;    % satellite  flight side start temperature
T_initial(4)= 280;    % satellite  tail sides  start temperature
T_initial(5)= 275;    % satellite  cold side   start temperature
T_initial(6)= 281;    % satellite  sun side    start temperature
T_initial(7)= 293.15; % instrument             start temperature
%
% you can also change the number of orbits (at the top) if you need more
%
% these were the only parameter you need to change
% try to reach a maximum temperature of 293.2 within 0.2K
% and reach an orbital stability of < 0.5K
% see in the command window the printed results

%external coating database
material = [          % nr x   alpha epsilon
'Solar cells       '; % nr 1   0.60, 0.90
'Aluminium         '; % nr 2   0.30, 0.15
'Aluminium VDA     '; % nr 3   0.20, 0.05
'Gold              '; % nr 4   0.23, 0.025
'Copper            '; % nr 5   0.26, 0.05
'Copper Black      '; % nr 6   0.98, 0.10
'Silver            '; % nr 7   0.05, 0.025
'Stainless steel   '; % nr 8   0.47, 0.15
'Titanium          '; % nr 9   0.50, 0.30
'Tungsten          '; % nr10   0.45, 0.09
'Teflon foil       '; % nr11   0.12, 0.80
'Kapton VDA SSM    '; % nr12   0.40, 0.80
'Surtec650         '; % nr13   0.38, 0.12
'OSR               '; % nr14   0.08, 0.80
'White paint       '; % nr15   0.20, 0.85
'Black anodised    '; % nr16   0.90, 0.80
'Black hole        '; % nr17   1.00, 1.00
'Black paint Z307  '; % nr18   0.95, 0.82
'Mylar SSM foil    '; % nr19   0.17, 0.76
'Kapton ITO foil   '; % nr20   0.54, 0.76
'Silver Teflon foil'; % nr21   0.13, 0.79
'Black MLI         '; % nr22   0.011875, 0.01025
'Mylar SSM MLI     '; % nr23   0.002125, 0.00950
'Kapton ITO MLI    '; % nr24   0.006750, 0.00950
'Silver Teflon MLI '];% nr25   0.001625, 0.009875

%alpha  = xxxx   %epsilon
alpha(1)= 0.60;  % 0.90
alpha(2)= 0.30;  % 0.15
alpha(3)= 0.20;  % 0.05
alpha(4)= 0.23;  % 0.025
alpha(5)= 0.26;  % 0.05
alpha(6)= 0.98;  % 0.10
alpha(7)= 0.05;  % 0.025
alpha(8)= 0.47;  % 0.15
alpha(9)= 0.50;  % 0.30
alpha(10)= 0.45;  % 0.09
alpha(11)= 0.12;  % 0.80
alpha(12)= 0.40;  % 0.80
alpha(13)= 0.38;  % 0.12
alpha(14)= 0.08;  % 0.80
alpha(15)= 0.20;  % 0.85
alpha(16)= 0.96;  % 0.80
alpha(17)= 1.00;  % 1.00
alpha(18)= 0.95;  % 0.82
alpha(19)= 0.17;  % 0.76
alpha(20)= 0.54;  % 0.76
alpha(21)= 0.13;  % 0.79
alpha(22)= 0.011875;  % 0.01025
alpha(23)= 0.002125;  % 0.00950
alpha(24)= 0.006750;  % 0.00950
alpha(25)= 0.001625;  % 0.009875

%epsilon = xxxx
epsilon(1)= 0.90;
epsilon(2)= 0.15;
epsilon(3)= 0.05;
epsilon(4)= 0.025;
epsilon(5)= 0.05;
epsilon(6)= 0.10;
epsilon(7)= 0.025;
epsilon(8)= 0.15;
epsilon(9)= 0.30;
epsilon(10)= 0.09;
epsilon(11)= 0.80;
epsilon(12)= 0.80;
epsilon(13)= 0.12;
epsilon(14)= 0.80;
epsilon(15)= 0.85;
epsilon(16)= 0.80;
epsilon(17)= 1.00;
epsilon(18)= 0.82;
epsilon(19)= 0.76;
epsilon(20)= 0.76;
epsilon(21)= 0.79;
epsilon(22)= 0.01025;
epsilon(23)= 0.00950;
epsilon(24)= 0.00950;
epsilon(25)= 0.009875;

% print out selected external coating properties
%
disp('Selected materials and main results of last orbit:');
disp(' ');
for i=1:6
    alpo(i)=alpha(select(i,1))*(select(i,2)/100)+ alpha(select(i,3))*(1-(select(i,2))/100);
    epso(i)=epsilon(select(i,1))*(select(i,2)/100)+ epsilon(select(i,3))*(1-(select(i,2))/100);
    disp (['side ',mat2str(i),'= ',mat2str(select(i,2)),'% ', material(select(i,1),:), ' and ',mat2str(100-select(i,2)),'% ', material(select(i,3),:)]);
end

% Heat capacity (J/K)   (may not =0)
MC(1:6)=900*5;  %  3 kg per aluminium panel + 2kg for satellite equipment
MC(7)=900*20;   % 20 kg for the instrument
MC(8)=10000;    % no thermal mass needed as it is a constant boundary node

%Internal power generation (W)
P_int(1:6)=4;  % 4W per panel of satelite HW distributed
P_int(7)=15;   % Instrument heatload

%constant temperatures for 1,2,3  (1= constant, 0= free)
T_const(:)=0;
T_const(8)=1;
%inital temperatures (K) of the nodes
T_initial(8)=4;  % space background temperature (4K) do not change !

%fill in conductive matrix
%use i.e. the convective heat transfer to env.
%conduction value  C = labda * A_cross / thickness
C(1,3)=Cpanel; C(3,1)=C(1,3); %panel-panel conductions
C(1,4)=Cpanel; C(4,1)=C(1,4);
C(1,5)=Cpanel; C(5,1)=C(1,5);
C(1,6)=Cpanel; C(6,1)=C(1,6);
C(2,3)=Cpanel; C(3,2)=C(2,3);
C(2,4)=Cpanel; C(4,2)=C(2,4);
C(2,5)=Cpanel; C(5,2)=C(2,5);
C(2,6)=Cpanel; C(6,2)=C(2,6);
C(3,5)=Cpanel; C(5,3)=C(3,5);
C(3,6)=Cpanel; C(6,3)=C(3,6);
C(4,5)=Cpanel; C(5,4)=C(4,5);
C(4,6)=Cpanel; C(6,4)=C(4,6);
C(7,5)=Cstrap; C(5,7)=C(7,5); %thermal coupling to cold side
C(7,2)=Cstruts; C(2,7)=C(7,2); %thermal coupling to nadit side

% End of inputs
%-------------------------

% convert to diagonal matrix
epsi=diag(epsi);
A=diag(A);

% Determine Gebhart B matrix
%---------------------------
% to be performed for surfaces/nodes within 1 enclosure at a time
% in case of more than one enclosure matrices should be split or to
% be made sure that each node that nodes do not belong to more enclosures
%
%Initial guess for B matrix
B = F*epsi;

%iterations Calculate Gebhart matrix
for i=1:50
    B=F*epsi+F*(diag(ones(nodes,1))-epsi)*B;
end

%Radiative exchange matrix R
%---------------------------
R=epsi*A*B;   % m^2

%but we can also replace the Gebhart results by the assignment results
%there is only a small difference

% for now only expanding with the external couplings
for i=1:6
    R(i,8)=epso(i)*A(i,i);
end

T=diag(T_initial);

%Fill conductive matrix for timestep estimate
%Can also be skipeed an done manually
% Make linearised radiative 'conductive' matrix (W/K)
    CR = Sigma*(R*T^3+ T^2*R*T + T*R*T^2+T^3*R);
% add conductive matrix
    CCR = CR + C;

%determine time step  (seconds)
%t_step=min(MC./sum(CCR,2))/16;   %time step should be 1/16th of minimum time constant in system
t_step=5;   %time step now taken as constant value
time=0:t_step:(t_end+t_step/2); % time vector (for plotting)
n_timesteps=length(time);       %number of time steps

% transient fluxes
F_sun=zeros(nodes,n_timesteps);  % External transient sun incident flux
F_alb=zeros(nodes,n_timesteps);  % External transient albedo incident flux
F_earth=zeros(nodes,n_timesteps);% External transient earthshine flux
P_sun=zeros(nodes,n_timesteps);  % External transient sun absorption
P_alb=zeros(nodes,n_timesteps);  % External transient albedo absorption
P_earth=zeros(nodes,n_timesteps);% External transient earthshine absorption
sun=zeros(1,n_timesteps);
theta=time*(2*pi/t_orbit);
orbit=floor(time/t_orbit);

% applying the external absorbed heatfluxes
%
for i=1:(n_timesteps-1)
    if le(theta(i)-(orbit(i)*2*pi), theta_eclipse)
        sun(i)=solar;
    end
    if ge(theta(i)-(orbit(i)*2*pi), 2*pi-theta_eclipse)
        sun(i)=solar;
    end
    % First only sun
    if cos(theta(i))>=0
        F_sun(1,i)=sun(i)*cos(theta(i))*cos(beta);
        P_sun(1,i)=F_sun(1,i)*A(1,1)*alpo(1);
    end
    if cos(theta(i))<=0
        F_sun(2,i)=sun(i)*(-1)*cos(theta(i))*cos(beta);
        P_sun(2,i)=F_sun(2,i)*A(2,2)*alpo(2);
    end
    if sin(theta(i))<=0
        F_sun(3,i)=sun(i)*(-1)*sin(theta(i))*cos(beta);
        P_sun(3,i)= F_sun(3,i)*A(3,3)*alpo(3);
    end
    if sin(theta(i))>=0
        F_sun(4,i)=sun(i)*sin(theta(i))*cos(beta);
        P_sun(4,i)=F_sun(4,i)*A(4,4)*alpo(4);
    end
        F_sun(5,i)=0;
        P_sun(5,i)=F_sun(5,i)*A(5,5)*alpo(5);
        F_sun(6,i)=sun(i)*sin(beta);
        P_sun(6,i)=F_sun(6,i)*A(6,6)*alpo(6);
    % End solar fluxes and powers
    % Albedo fluxes and powers to be added
    if cos(theta(i))>=0
        alb=sun(i)*albedo*cos(theta(i))*cos(beta);
        F_alb(1,i)=0*alb;                     % no albedo on zenith side
        P_alb(1,i)=F_alb(1,i)*A(1,1)*alpo(1);
        F_alb(2,i)=VF_nadir*alb;
        P_alb(2,i)=F_alb(2,i)*A(2,2)*alpo(2);
        alb_limb=VF_limb*alb;
        F_alb(3,i)=alb_limb;
        P_alb(3,i)=F_alb(3,i)*A(3,3)*alpo(3);
        F_alb(4,i)=alb_limb;
        P_alb(4,i)=F_alb(4,i)*A(4,4)*alpo(4);
        F_alb(5,i)=alb_limb;
        P_alb(5,i)=F_alb(5,i)*A(5,5)*alpo(5);
        F_alb(6,i)=alb_limb;
        P_alb(6,i)=F_alb(6,i)*A(6,6)*alpo(6);
    end
    % end albedo fluxes and powers
    % Earth radiation fluxes and power to be added
    earthshine=Sigma*Tearth^4;
    F_earth(1,i)=0*earthshine;   % no earthshine on zenith side
    P_earth(1,i)=F_earth(1,i)*A(1,1)*epso(1);
    earth_nadir = VF_nadir*earthshine;
    F_earth(2,i)=earth_nadir;
    P_earth(2,i)=F_earth(2,i)*A(2,2)*epso(2);
    earth_limb = VF_limb*earthshine;
    F_earth(3,i)=earth_limb;
    P_earth(3,i)=F_earth(3,i)*A(3,3)*epso(3);
    F_earth(4,i)=earth_limb;
    P_earth(4,i)=F_earth(4,i)*A(4,4)*epso(4);
    F_earth(5,i)=earth_limb;
    P_earth(5,i)=F_earth(5,i)*A(5,5)*epso(5);
    F_earth(6,i)=earth_limb;
    P_earth(6,i)=F_earth(6,i)*A(6,6)*epso(6);
end

%Results matrix for temperature
T_result=zeros(nodes,n_timesteps);

%determine heat exchange

T_result(:,1)=T_initial;
for i=1:(n_timesteps-1)
    T=diag(T_result(:,i));
% Manner1: direct radiative flux calculation
%    Q=Sigma*( (T.^4)*R - R*(T.^4) );
%    dT=t_step*(P_internal-sum(Q,2))./MC;
%
% Manner2: first make linearisation of radiative matrix
% makes adding of conductive matrix easier)
%
% Make linearised radiative 'conductive' matrix (W/K)
    CR = Sigma*(R*T^3+ T^2*R*T + T*R*T^2+T^3*R);
% add conductive matrix
    CCR = CR + C;
    Q=( T*CCR - CCR*T );
%
% rest is identical
    dT=t_step*(P_sun(:,i)+P_alb(:,i)+P_earth(:,i)+P_int-sum(Q,2))./MC;
    dT=dT.*(~T_const);
    T_result(:,i+1)=T_result(:,i)+dT;
end

% plotting the results
% comment out what you don't need
figure(1);
time=linspace(0,t_end,n_timesteps);
plot(time,T_result(1,:),'r--',time,T_result(2,:),'g',time,T_result(3,:),'m',time,T_result(4,:),'c--',time,T_result(5,:),'b',time,T_result(6,:),'k',time,T_result(7,:),'r');
grid on;
set(gca,'XTick',0:6000:(t_orbit*orbits));
%set(gca,'XTick',0:t_orbit:(t_orbit*orbits));
%set(gca,'YTick',200:5:350)
legend('Zenith','Nadir','Flight','Tail','Cold','Sun','Instrument');
xlabel('time (s)')
ylabel('Temperature (K)')
title('temperature transients')

% % plotting the results
% % comment out what you don't need
% figure(1);
% time=linspace(0,t_end,n_timesteps);
% plot(time,T_result(1,:),'r--',time,T_result(2,:),'g',time,T_result(3,:),'m',time,T_result(4,:),'c--',time,T_result(5,:),'b',time,T_result(6,:),'k',time,T_result(7,:),'r');
% grid on;
% set(gca,'XTick',0:6000:(t_orbit*orbits));
% %set(gca,'XTick',0:t_orbit:(t_orbit*orbits));
% %set(gca,'YTick',200:5:350)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun','Instrument');
% xlabel('time (s)')
% ylabel('Temperature (K)')
% title('temperature transients')

maximum=max(T_result(7,round(n_timesteps-t_orbit/t_step):n_timesteps))
minimum=min(T_result(7,round(n_timesteps-t_orbit/t_step):n_timesteps))
variation=maximum-minimum

% % additional figures about the absorbed orbital fluxes
% % you can (un)comment these if you want
% %
% steps = round(t_orbit/t_step);
% time2=linspace(0,t_orbit,steps);
%
% figure(2); % sun incident fluxes over 1 orbit
% plot(time2, F_sun(1,1:steps),'r',time2,F_sun(2,1:steps),'g',time2,F_sun(3,1:steps),'m',time2,F_sun(4,1:steps),'c',time2,F_sun(5,1:steps),'b',time2,F_sun(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:1500:(t_orbit*orbits));
% %set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:100:1400)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Flux (W/m2)')
% title('Sun heatfluxes')
%
% figure(3); % albedo incident fluxes over 1 orbit
% plot(time2,F_alb(1,1:steps),'r',time2,F_alb(2,1:steps),'g',time2,F_alb(3,1:steps),'m',time2,F_alb(4,1:steps),'c',time2,F_alb(5,1:steps),'b',time2,F_alb(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:1500:(t_orbit*orbits));
% %set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:10:500)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Flux (W/m2)')
% title('Albedo heatfluxes')
%
% figure(4); % Earth incident fluxes over 1 orbit
% plot(time2,F_earth(1,1:steps),'r',time2,F_earth(2,1:steps),'g',time2,F_earth(3,1:steps),'m',time2,F_earth(4,1:steps),'c',time2,F_earth(5,1:steps),'b',time2,F_earth(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:1500:(t_orbit*orbits));
% %set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:50:400)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Flux (W/m2)')
% title('Earth heatfluxes')
%
% additional figures about the absorbed orbital powers
% you can (un)comment these if you want
%
% steps = t_orbit/t_step;
% time2=linspace(0,t_orbit,steps);
%
% figure(5); % sun aborbed fluxes over 1 orbit
% plot(time2,P_sun(1,1:steps),'r',time2,P_sun(2,1:steps),'g',time2,P_sun(3,1:steps),'m',time2,P_sun(4,1:steps),'c',time2,P_sun(5,1:steps),'b',time2,P_sun(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:100:1400)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Power (W)')
% title('Sun absorbed heatloads')
%
% figure(6); % albedo aborbed fluxes over 1 orbit
% plot(time2,P_alb(1,1:steps),'r',time2,P_alb(2,1:steps),'g',time2,P_alb(3,1:steps),'m',time2,P_alb(4,1:steps),'c',time2,P_alb(5,1:steps),'b',time2,P_alb(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:10:500)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Power (W)')
% title('Albedo absorbed heatloads')
%
% figure(7); % Earth aborbed fluxes over 1 orbit
% plot(time2,P_earth(1,1:steps),'r',time2,P_earth(2,1:steps),'g',time2,P_earth(3,1:steps),'m',time2,P_earth(4,1:steps),'c',time2,P_earth(5,1:steps),'b',time2,P_earth(6,1:steps),'k');
% grid on;
% grid on;
% set(gca,'XTick',0:(t_orbit)/4:(t_orbit*1));
% %set(gca,'YTick',0:50:400)
% legend('Zenith','Nadir','Flight','Tail','Cold','Sun');
% xlabel('time (s)')
% ylabel('Power (W)')
% title('Earth absorbed heatloads')
