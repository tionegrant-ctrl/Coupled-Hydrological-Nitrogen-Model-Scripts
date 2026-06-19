function [depth, Storage, flux, Temp_C] = HydroBal(Time, Temperature,Humidity,WindSpeed, SolarRadiation, Rainfall, elevation, params)
% HydroBal - Pond hydrologic balance simulation
% Inputs
%   Time            : datetime vector
%   Temperature     : air temperature [deg F]
%   Humidity        : Relative Humidity, %
%   WindSpeed       : Wind Speed, mph 
%   SolarRadiation  : solar radiation [W/m^2]
%   Rainfall        : rainfall per timestep [in]
%   elevation       : initial pond elevation [ft]
%   params          : Evapotranspiration/Runoff/seepage calibrated
              
% Outputs
%   depth           : pond depth [m]
%   Storage         : pond storage [m^3]
%   flux            : structure of flux components
%   Temperature     : Air temperature [deg C]

% Basic checks
% -----------------------------
n = length(Time);

if any([length(Temperature), length(Humidity), length(WindSpeed) ,length(SolarRadiation), length(Rainfall)] ~= n)
    error('Time, Temperature,Humidity, WindSpeed, SolarRadiation, and Rainfall must have the same length.');
end
% Time step [s]
% -----------------------------
if n < 2
    error('Time vector must contain at least two timesteps.');
end

if isdatetime(Time)
    dt_sec = seconds(Time(2) - Time(1));
else
    dt_sec = (Time(2) - Time(1)) * 86400;
end

if dt_sec <= 0
    error('Time vector must be increasing.');
end
if nargin < 8 || isempty(params)
    params = struct();
end

% Calibrated parameters
p.Kc     = 1;
p.CN     = 89.1938;
p.Ks     = 0.0019;
p.psi_f = 0.4937;
p.dtheta = 0.1938;
p.Bk     = 0.1245;
p.B2_min = 1211.2;
p.B2_max = 1323.1;
p.lambda = 0.8410;
p.c_b    = 110.9527;
p.K_base = 0.1393;        

% Overwrite defaults with any supplied calibration parameters
fn = fieldnames(params);
for ii = 1:numel(fn)
    p.(fn{ii}) = params.(fn{ii});
end

% -----------------------------
% Variable Allocation
% -----------------------------
depth   = zeros(1, n);   % m
Storage = zeros(1, n);   % m^3
S_Area  = zeros(1, n);   % m^2
z_wt    = zeros(1, n);   % m
ET_mm   = zeros(1, n);   % mm/step
F_cum   = zeros(1, n);   % m^3/step
Rain_vol = zeros(1, n);  % m^3/step
ET_vol  = zeros(1, n);   % m^3/step
Runoff   = zeros(1, n);  % m^3/step
Out_vol  = zeros(1, n);  % m^3/step
In1_vol  = zeros(1, n);  % m^3/step
In2_vol  = zeros(1, n);  % m^3/step
Seep_vol = zeros(1, n);  % m^3/step
Temp_C   = zeros(1, n);  % degC/step

B2_store   = zeros(1,n);
X2_store   = zeros(1,n);
S2_store   = zeros(1,n);
H2_store   = zeros(1,n);
Q2_store   = zeros(1,n);
A2_store   = zeros(1,n);   % slow store
% -----------------------------
% Initial condition
% -----------------------------
% elevation appears to be in ft; convert relative stage to depth in m
depth(1) = max((elevation - 22.7) / 3.281, 0);

% storage-depth polynomial
storage_from_depth = @(d) 1047.8*d.^3 + 1936.0*d.^2 + 4809.9*d - 1142.5;

% area-depth polynomial
area_from_depth = @(d) max(-265.3*d.^2 + 11889*d + 770.34, 0);

S_Area(1)  = area_from_depth(depth(1));
Storage(1) = max(storage_from_depth(depth(1)), 0);

% Constants
% -----------------------------
% Penman-Monteith ET
albedo = 0.23;      % Albedo - Vegetated/Wetland-type cover 
G      = 0;         % Heat Storage term 
gamma  = 0.0665;    % Psychrometric constant, kPa/deg C
Kc_wetland =p.Kc;   % Vegetation/wetland coefficient for plant filled pond. params.Kc for calibration 

% Weir Constants
CW = 0.85;        % Broad Crest Weir discharge Coefficent params.CW for calibration
g  = 9.81;          % Gravitational constant
B  = 0.178;         % Weir dimension

% Curve Number Runoff Constants
CN = p.CN;                           % Curve number function for hydroligcal soil group. params.CN for calibration
S_cn_mm = (1000/CN - 10)*25.4;       % mm
Ia_mm   = 0.2 * S_cn_mm;             % mm
watershedArea = 23067.1;             % m^2

dry_hour = 0; 
STORM_RESET = 6;              % Strom Rest after 6 dry hours
P_storm = 0;                  % cumulative storm rainfall [in]
Qcum_prev = 0;                % cumulative runoff depth [in]

% Botton Seepage Parameter: Green Ampt Equation
Ks = p.Ks;               % Effective Saturated conductivity [m/hr]
F_min  = 0.005;               % Prevents singularity at startup [m]
psi_f = p.psi_f;         % wetting front suction head [m]
dtheta = p.dtheta;       % moisture deficit [-]
% Water Table depth Interpolation 
% Monthly Representative depth from Pond bottom to Water table [m]
% -----------------------------
z_month =[0.908,0.980,1.222,1.276,1.276,0.680,0.678, ...
    0.678,0.678,0.678,0.696,0.908];

if isdatetime(Time)
    yr = year(Time(1));
    t_month = [datetime(yr,1,15) datetime(yr,2,15) datetime(yr,3,15)...
        datetime(yr,4,15) datetime(yr,5,15) datetime(yr,6,15)...
        datetime(yr,7,15) datetime(yr,8,15) datetime(yr,9,15)...
        datetime(yr,10,15) datetime(yr,11,15) datetime(yr,12,15)];

    % End of year interpolation 
    t_month_ext = [t_month, datetime(yr+1,1,15)];
    z_month_ext = [z_month, z_month(1)];

    z_wt = interp1(posixtime(t_month_ext), z_month_ext, posixtime(Time), 'linear', 'extrap');
else 
    error('Time should be datetime for water table interpolation')
end

% Inflow 1 Baseline initialization
% -----------------------------
b_1 = zeros(1, n);
h_b1 = zeros(1, n);

b_1(1) = 0.015; % Inflow 1 Baseline Initial

% Event coefficients: Inflow 1
b1_0 = 3.0817e-5;
b1_1 = 1.1073e-4;
b1_2 = 1.0852e-4;
b1_3 = 5.5987e-5;
b1_4 = 1.4279e-4;
b1_5 = -1.3977e-4;
b1_6 = 6.0455e-4;

% Inflow 2 Baseline initialization
% --------------------------------
X2_mod  = zeros(1,n);     % modeled event component
S2_mod  = zeros(1,n);     % modeled total stage

A_slow  = zeros(1,n);     % Slow Antecedent Rainfall State
B2      = zeros(1,n);     % Recession Factor
% Event stage coefficients
Bk  = p.Bk;               % Inflow 2 parameter coefficient. params.Bk for calibration
alp = 0.995;               % Quick Recession
z_c = 1194.8;             % Elevation pond opening [cm]
  
% Lagged Event Coefficients
b2_0 = 0.000341;
b2_1 = -0.003703;
b2_2 = -0.000206;
b2_3 = 0.001492;
b2_4 = 0.001469;
b2_5 = -0.0003;
b2_6 = 0.001228;

% Baseline Stage coefficients 
lambda = p.lambda;          % Slow Baseline recession
B2_min  = p.B2_min;         % Baseline stage flow 
B2_max  = p.B2_max;         % Baseline below flow structure
c_b     = p.c_b;            % Slow Antecedent storage convertor to stage [cm]

% Baseflow 
K_base = p.K_base;      % Baseflow coefficient
z_base = 1339;        % Flow theshold

% Main Simulation
for t = 1:n

    % update surface area from current depth
    S_Area(t) = area_from_depth(depth(t));

    % ---- Rainfall volume ----
    rain_m = Rainfall(t) / 1000;     % mm to m
    Rain_vol(t) = rain_m * S_Area(t); % m^3/step

    % ---- PET / evaporation volume ----
    Temp_C(t) = (Temperature(t) - 32) * (5/9);      % F to C conversion 
    RH = max(0, min(Humidity(t), 100));          % Relative Humidity boundaries
    u2 = max(WindSpeed(t),0) * 0.44704;          % Windspeed from mph to m/s
    Solar  = max(SolarRadiation(t), 0);          % W/m^2
    Rs_step = (Solar * dt_sec) / 1e6;            % MJ/m^2 over timestep

    Rns =(1-albedo)*Rs_step;                     %Approximate net shortwave radiation 
    Rn = (max(Rns, 0));

    e_s   = 0.6108 * exp((17.27 * Temp_C(t)) / (Temp_C(t) + 237.3));  %Saturation vapor Pressure , kPa
    e_a   = (RH/100)*e_s;
    
    Delta = (4098 * e_s) / ((Temp_C(t) + 237.3)^2); %Slope of Saturation vapor pressure curve, kPa/deg C

    % Penman -Monteith Reference ET
    Et_mm_step = ( ...
    0.408 * Delta * (Rn - G) + ...
    gamma * (37 / (Temp_C(t) + 273.15)) * u2 * (e_s - e_a) ...
    ) / (Delta + gamma * (1 + 0.34 * u2));

    Et_mm_step = max (Et_mm_step,0);
    
    ET_mm(t) =Kc_wetland * Et_mm_step;   

    ET_vol(t) = (ET_mm(t) / 1000) * S_Area(t);   % m^3/step

    % ---- Runoff (CN method) ----
    r_mm = Rainfall(t); % mm to inches for CN

    if r_mm <= 0
        dry_hour = dry_hour + 1;
        if dry_hour >= STORM_RESET
            P_storm = 0;
            Qcum_prev = 0;
        end
        Runoff(t) = 0;
    else
        dry_hour = 0 ;          % any rain resets
        P_storm = P_storm + r_mm;

        if P_storm > Ia_mm
            Qcum_new = ((P_storm - Ia_mm)^2) / (P_storm + 0.8 * S_cn_mm);
            Q_inc_mm = max(Qcum_new - Qcum_prev, 0); % inches this step
            Qcum_prev = Qcum_new;
            runoff_m = Q_inc_mm /1000;               % mm conversion to m
            Runoff(t) = runoff_m * watershedArea;    % Catchment Volume
        else
            Runoff(t) = 0;
        end
    end

    % ---- Outflow (weir) ----
    % Head based on current water elevation above crest
    water_elev_ft = 22.7 + depth(t) * 3.281;        % inferred ft
    Head = max((water_elev_ft - 28.06) / 3.281, 0); % ft->m head above crest

    Qout = CW * (2/3) * B * sqrt(2*g) * Head^(3/2); % m^3/s
    Out_vol(t) = Qout * dt_sec;                     % m^3/step

    % ---- Inflow 1----
    % Baseline stage component
    if t >= 2
        k_1 = 0.5;
        b_1(t) = b_1(t-1);
        h_b1(t) = k_1/(2-k_1)* b_1(t) +  (1-k_1)/(2-k_1)*b_1(t);
    end

    % Rainfall coefficent initialization
    r = zeros(1,7);
    for k = 0:6
        idx = t - k;
        if idx >= 1
            r(k+1) = Rainfall(idx)/25.4;
        end
    end
    % Inflow 1 lagged rainfall Equation
    h_e1 = b1_0*r(1) + b1_1*r(2) + b1_2*r(3) + b1_3*r(4) + ...
           b1_4*r(5) + b1_5*r(6) + b1_6*r(7);
    % Inflow 1 Flow Equation
    h1 = h_b1(t) + h_e1;
    Q1 = 15.21 * ((h1^2 * (1.83 + 0.38*h1)) / (1.83 + 2.14*h1)); %  m^3/s
    In1_vol(t) = max(Q1, 0) * dt_sec;

    % Inflow 2 Recession Storage Equation
    % Baseline stage component
    if t==1
        A_slow(t)= 0;
    else
        A_slow(t) = lambda * A_slow(t-1) + Rainfall(t)/25.4;
    end
    B2(t)= B2_min + c_b * A_slow(t);
    B2(t) = min(B2_max, max(B2_min,B2(t)));
    % Event Response Equation 
    if t == 1
    X2_mod(t) = 0;  
    else
    storm_response = b2_0*r(1) + b2_1*r(2) + b2_2*r(3) + ...
                 b2_3*r(4) + b2_4*r(5) + b2_5*r(6) + b2_6*r(7);

    X2_mod(t) = max(0, alp * X2_mod(t-1) + storm_response);
    end
    % Modeled Stage Equation
    S2_mod(t) = B2(t) + X2_mod(t);    
    % Height over pond entry elevation
    H2 = max(0, (S2_mod(t) - z_c)/100);     % Water height over control structure [cm] to [m]
    % Inflow 2 Flow Eqaution
    Q2_event = Bk * H2^(3/2);
    Q2_base = K_base * max(0, (B2(t) - z_base)/100);
    Q2 = Q2_event + Q2_base;
    In2_vol(t) = Q2 * dt_sec;

    B2_store(t) = B2(t);
    X2_store(t) = X2_mod(t);
    S2_store(t) = S2_mod(t);
    H2_store(t) = H2;
    Q2_store(t) = Q2;
    A2_store(t) = A_slow(t);

    % Reset if pond dries
    if depth(t) <= 0.01
        F_cum(t) = 0;
    end
    h_p     = max(depth(t), 0);
    z_wt_t  = z_wt(t);

    F_limit = z_wt_t * dtheta;           % wetting front depth when it hits Water Table
    damping = z_wt_t / (z_wt_t + h_p);  % original damping term
    
    if F_cum(t) < F_limit
        % Phase 1 — Green-Ampt
        F_use = max(F_cum(t), F_min);
        f_ga  = Ks * (1 +  dtheta*(psi_f + h_p) / F_use);
        q_i   = f_ga * damping;
    else
  % Phase 2 — Darcy flow driven equation 
  % Gradient = pond head / soil thickness to water table
        q_i = Ks * (1+ h_p / max(z_wt_t, 0.05))*damping;
    end
    q_i = min(q_i, 0.01);                             % cap [m/hr]
    Seep_vol(t) = q_i * S_Area(t) * (dt_sec / 3600);  % m³/step
  
    % Advance F_cum but hold at F_limit once saturated
    infil_step = q_i * (dt_sec / 3600);
    if t < n
        F_cum(t+1) = min(F_cum(t) + infil_step, F_limit);
    end
        % ---- Storage update ----
    if t < n
        Storage(t+1) = Storage(t) + In1_vol(t) +In2_vol(t) + Rain_vol(t) + ...
                       Runoff(t) - Out_vol(t) - ET_vol(t)- Seep_vol(t); 

        Storage(t+1) = max(Storage(t+1), 0);

        % solve cubic storage-depth relation for depth(t+1)
        f = @(d) storage_from_depth(d) - Storage(t+1);

        % use previous depth as initial guess
        d0 = max(depth(t), 0.01);
        try
            depth(t+1) = fzero(f, [0, max(5, d0 + 5)]);
        catch
            % fallback
            depth(t+1) = max(d0, 0);
        end
    end
end
% Package fluxes
% -----------------------------
flux.Rain_vol = Rain_vol;
flux.ET_mm    = ET_mm;
flux.ET_vol   = ET_vol;
flux.Runoff   = Runoff;
flux.Out_vol  = Out_vol;
flux.In1_vol  = In1_vol;
flux.In2_vol  = In2_vol;
flux.S_Area   = S_Area;
flux.Seep_vol = Seep_vol;
flux.z_wt     = z_wt;
flux.F_cum    = F_cum;
flux.B2      = B2_store;
flux.X2      = X2_store;
flux.S2      = S2_store;
flux.H2      = H2_store;
flux.Q2      = Q2_store;
flux.A2      = A2_store;
end
