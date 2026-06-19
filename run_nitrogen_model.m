function results = run_nitrogen_model(modelMonths, p)
if ~isfield(p, 'f_upt_ON')
    p.f_upt_ON = 1;
end
if ~isfield(p, 'k_DNRA')
    p.k_DNRA = 0;
end
% Default Atomspheric deposition Data: Southest region 2020-2022
% [kg-N/ha/yr]
if ~isfield (p, 'Ndep_oxi') % total oxidized -> NO3
    p.Ndep_oxi = 3.4;
end
if ~isfield (p, 'Ndep_red') % total reduced -> NH4
    p.Ndep_red = 5.01;
end
if ~isfield (p,'f_wet')     % wet fraction
    p.f_wet = 0.423;
end
if ~isfield (p,'P_annual')  % annual rainfall depth[m], Tampa
    p.P_annual = 1.3;
end
% ---------------------------------------------------------
% Derived organic N pools
% ---------------------------------------------------------
modelMonths.In1_ON = modelMonths.In1_TKN - modelMonths.In1_NH4;
modelMonths.In1_ON(modelMonths.In1_ON < 0) = 0;

modelMonths.In2_ON = modelMonths.In2_TKN - modelMonths.In2_NH4;
modelMonths.In2_ON(modelMonths.In2_ON < 0) = 0;

modelMonths.Pond_ON = modelMonths.Pond_TKN - modelMonths.Pond_NH4;
modelMonths.Pond_ON(modelMonths.Pond_ON < 0) = 0;

area_from_depth = @(d) max(-265.3*d.^2 + 11889*d + 770.34, 0);
modelMonths.Pond_Area = area_from_depth(modelMonths.Depth_m);
% ---------------------------------------------------------
% Fill forcing gaps
% ---------------------------------------------------------
modelMonths.Pond_DO = fillmissing(modelMonths.Pond_DO, 'linear', 'EndValues','nearest');

% Water temperature from air temperature
a_Tw = 13.517;   % intercept [deg C]
b_Tw = 0.5037;   % slope [-]
modelMonths.WaterTemp_model = a_Tw + b_Tw * modelMonths.Air_Temp;

% Precipitation concentration [mg/L] for the WET portion
C_wet_NO3 = 0.1 * (p.f_wet*p.Ndep_oxi) / p.P_annual;
C_wet_NH4 = 0.1 * (p.f_wet*p.Ndep_red) / p.P_annual;
%dry areal rate [kg-N/ha/yr]
D_dry_NO3 = (1-p.f_wet)*p.Ndep_oxi;
D_dry_NH4 = (1-p.f_wet)*p.Ndep_red;

% ---------------------------------------------------------
% Initialize state variables as mass [kg]
% ---------------------------------------------------------
V0 = modelMonths.Storage_m3(1);

NH4 = zeros(height(modelMonths),1);
NO3 = zeros(height(modelMonths),1);
ON  = zeros(height(modelMonths),1);

% Monthly process/load diagnostics [kg/month]
Diag_Lin_NH4    = zeros(height(modelMonths),1);
Diag_Lin_NO3    = zeros(height(modelMonths),1);
Diag_Lin_ON     = zeros(height(modelMonths),1);

Diag_Lout_NH4   = zeros(height(modelMonths),1);
Diag_Lout_NO3   = zeros(height(modelMonths),1);
Diag_Lout_ON    = zeros(height(modelMonths),1);

Diag_Rmin       = zeros(height(modelMonths),1);
Diag_Rnit       = zeros(height(modelMonths),1);
Diag_Rden       = zeros(height(modelMonths),1);
Diag_RuptNH4    = zeros(height(modelMonths),1);
Diag_RuptNO3    = zeros(height(modelMonths),1);
Diag_Rsettle    = zeros(height(modelMonths),1);
Diag_R_DNRA     = zeros(height(modelMonths),1);

Diag_Ldep_NH4   = zeros(height(modelMonths),1);
Diag_Ldep_NO3   = zeros(height(modelMonths),1);

NH4(1) = modelMonths.Pond_NH4(1) * V0 * 1e-3;
NO3(1) = modelMonths.Pond_NO3(1) * V0 * 1e-3;
ON(1)  = modelMonths.Pond_ON(1)  * V0 * 1e-3;

if any(isnan([NH4(1), NO3(1), ON(1), V0]))
    error('Initial nitrogen state contains NaN values.');
end

% ---------------------------------------------------------
% Monthly loop with internal daily substeps
% ---------------------------------------------------------
for k = 2:height(modelMonths)

    Vprev_month = modelMonths.Storage_m3(k-1);
    Vcurr_month = modelMonths.Storage_m3(k);

    if isnan(Vprev_month) || Vprev_month <= 0
        NH4(k) = NH4(k-1);
        NO3(k) = NO3(k-1);
        ON(k)  = ON(k-1);
        continue
    end

    if isnan(Vcurr_month) || Vcurr_month <= 0
        Vcurr_month = Vprev_month;
    end

    % Monthly timestep in days
    dt_days = days(modelMonths.Month(k) - modelMonths.Month(k-1));
    if isnan(dt_days) || dt_days <= 0
        dt_days = 30;
    end

    % Internal daily substeps
    nSub = max(1, round(dt_days));
    dt_sub = dt_days / nSub;

    % Monthly Surface Area 
    A_ha = modelMonths.Pond_Area(k)/1e4;
    
    if isnan(A_ha)||A_ha< 0
        A_ha = 0;
    end

    % Convert monthly volumes to per-substep volumes
    Qin1_sub = modelMonths.In1_m3(k) / nSub;
    Qin2_sub = modelMonths.In2_m3(k) / nSub;
    Qout_sub = modelMonths.Out_m3(k) / nSub;

    % Monthly boundary concentrations held constant within month
    Cin1_NH4 = modelMonths.In1_NH4(k);
    Cin1_NO3 = modelMonths.In1_NO3(k);
    Cin1_ON  = modelMonths.In1_ON(k);

    Cin2_NH4 = modelMonths.In2_NH4(k);
    Cin2_NO3 = modelMonths.In2_NO3(k);
    Cin2_ON  = modelMonths.In2_ON(k);

    DOmgL = modelMonths.Pond_DO(k);
    TempC = modelMonths.WaterTemp_model(k);

    % Check forcing values before entering substep loop
    if any(isnan([Qin1_sub, Qin2_sub, Qout_sub, ...
                  Cin1_NH4, Cin1_NO3, Cin1_ON, ...
                  Cin2_NH4, Cin2_NO3, Cin2_ON, ...
                  DOmgL, TempC, Vprev_month, Vcurr_month]))
        error('Missing forcing at month %d (%s).', ...
            k, datestr(modelMonths.Month(k)));
    end

    % Start month from previous month ending state
    NH4_sub = NH4(k-1);
    NO3_sub = NO3(k-1);
    ON_sub  = ON(k-1);
    % Reset monthly diagnostic sums
    sum_Lin_NH4  = 0;
    sum_Lin_NO3  = 0;
    sum_Lin_ON   = 0;

    sum_Lout_NH4 = 0;
    sum_Lout_NO3 = 0;
    sum_Lout_ON  = 0;

    sum_Rmin     = 0;
    sum_Rnit     = 0;
    sum_Rden     = 0;
    sum_RuptNH4  = 0;
    sum_RuptNO3  = 0;
    sum_Rsettle  = 0;
    sum_R_DNRA   = 0;
    
    sum_Ldep_NH4 = 0;
    sum_Ldep_NO3 = 0;

    for j = 1:nSub

        % Interpolate storage across month
        frac = (j-1) / nSub;
        Vsub = Vprev_month + frac * (Vcurr_month - Vprev_month);

        if isnan(Vsub) || Vsub <= 0
            Vsub = Vprev_month;
        end

        % Rainfall associated with wet atmospheric deposition
        Rain_sub = modelMonths.Rain_m3(k) / nSub; % m^3/substep onto pond surface
        
        % Lake concentrations at current substep [mg/L]
        C_lake_NH4 = NH4_sub / Vsub * 1e3;
        C_lake_NO3 = NO3_sub / Vsub * 1e3;
        C_lake_ON  = ON_sub  / Vsub * 1e3;

        % Advective inputs [kg/substep]
        Lin_NH4 = Qin1_sub * Cin1_NH4 * 1e-3 + ...
                  Qin2_sub * Cin2_NH4 * 1e-3;

        Lin_NO3 = Qin1_sub * Cin1_NO3 * 1e-3 + ...
                  Qin2_sub * Cin2_NO3 * 1e-3;

        Lin_ON = Qin1_sub * Cin1_ON * 1e-3 + ...
                  Qin2_sub * Cin2_ON * 1e-3;

        % Atmospheric  Deposition [kg/substep] 
        % wet deposition rides on rainfall (rain treated as an inflow)
        Lwet_NO3 = Rain_sub * C_wet_NO3 * 1e-3;
        Lwet_NH4 = Rain_sub * C_wet_NH4 * 1e-3;
        % dry deposition stays area- and time-based
        Ldry_NO3 = D_dry_NO3 * A_ha * (dt_sub/365.25);
        Ldry_NH4 = D_dry_NH4 * A_ha * (dt_sub/365.25);

        Ldep_NO3 = Lwet_NO3 + Ldry_NO3;
        Ldep_NH4 = Lwet_NH4 + Ldry_NH4;

        % Advective outputs [kg/substep]
        Lout_NH4 = Qout_sub * C_lake_NH4 * 1e-3;
        Lout_NO3 = Qout_sub * C_lake_NO3 * 1e-3;
        Lout_ON  = Qout_sub * C_lake_ON  * 1e-3;

        % Temperature and DO modifiers
        fT_min = p.theta_min^(TempC - 20);
        fT_nit = p.theta_nit^(TempC - 20);
        fT_den = p.theta_den^(TempC - 20);
        fDO_nit = DOmgL / (p.KDO_nit + max(DOmgL,0));
        fDO_den = p.KDO_den / (p.KDO_den + max(DOmgL,0));

        % Reaction terms [kg/substep]
        Rmin = p.k_min * fT_min * ON_sub * dt_sub;
        Rnit = p.k_nit * fT_nit * fDO_nit * NH4_sub * dt_sub;
        Rden_R = p.k_den * fT_den * fDO_den * NO3_sub * dt_sub;
        RuptNH4 = p.k_upt_nh4 * fT_min * NH4_sub * dt_sub;
        RuptNO3 = p.k_upt_no3 * fT_min * NO3_sub * dt_sub;
        R_DNRA_R = p.k_DNRA * fT_den * fDO_den * NO3_sub*dt_sub;
        Rsettle = p.k_set * ON_sub * dt_sub;

        TotalDemand = Rden_R + R_DNRA_R;
        scalefactor = min(1,NO3_sub/max(TotalDemand, 1e-12));
        Rden = Rden_R* scalefactor;
        R_DNRA = R_DNRA_R* scalefactor;
        

        % Accumulate monthly diagnostics [kg/month]
        sum_Lin_NH4  = sum_Lin_NH4  + Lin_NH4;
        sum_Lin_NO3  = sum_Lin_NO3  + Lin_NO3;
        sum_Lin_ON   = sum_Lin_ON   + Lin_ON;

        sum_Lout_NH4 = sum_Lout_NH4 + Lout_NH4;
        sum_Lout_NO3 = sum_Lout_NO3 + Lout_NO3;
        sum_Lout_ON  = sum_Lout_ON  + Lout_ON;

        sum_Rmin     = sum_Rmin     + Rmin;
        sum_Rnit     = sum_Rnit     + Rnit;
        sum_Rden     = sum_Rden     + Rden;
        sum_RuptNH4  = sum_RuptNH4  + RuptNH4;
        sum_RuptNO3  = sum_RuptNO3  + RuptNO3;
        sum_Rsettle  = sum_Rsettle  + Rsettle;
        sum_R_DNRA   = sum_R_DNRA   + R_DNRA;

        sum_Ldep_NH4 =  sum_Ldep_NH4 + Ldep_NH4;
        sum_Ldep_NO3 =  sum_Ldep_NO3 + Ldep_NO3;

        % State updates [kg]
        NH4_new = NH4_sub + Lin_NH4 - Lout_NH4 + Ldep_NH4 + Rmin - Rnit - RuptNH4 + R_DNRA;
        NO3_new = NO3_sub + Lin_NO3 - Lout_NO3 + Ldep_NO3 + Rnit - Rden - RuptNO3 - R_DNRA;
        ON_new = ON_sub + Lin_ON - Lout_ON - Rmin + p.f_upt_ON * (RuptNH4 + RuptNO3) - Rsettle;        
        
        % Catch numerical problems
        if any(isnan([NH4_new, NO3_new, ON_new]))
            error('NaN detected at month %d, substep %d.', k, j);
        end

        % Enforce nonnegative mass
        NH4_sub = max(NH4_new, 0);
        NO3_sub = max(NO3_new, 0);
        ON_sub  = max(ON_new, 0);
    end

    % Save end-of-month state
    NH4(k) = NH4_sub;
    NO3(k) = NO3_sub;
    ON(k)  = ON_sub;
    % Save monthly diagnostic totals
    Diag_Lin_NH4(k)  = sum_Lin_NH4;
    Diag_Lin_NO3(k)  = sum_Lin_NO3;
    Diag_Lin_ON(k)   = sum_Lin_ON;

    Diag_Lout_NH4(k) = sum_Lout_NH4;
    Diag_Lout_NO3(k) = sum_Lout_NO3;
    Diag_Lout_ON(k)  = sum_Lout_ON;
    
    Diag_Rmin(k)     = sum_Rmin;
    Diag_Rnit(k)     = sum_Rnit;
    Diag_Rden(k)     = sum_Rden;
    Diag_RuptNH4(k)  = sum_RuptNH4;
    Diag_RuptNO3(k)  = sum_RuptNO3;
    Diag_Rsettle(k)  = sum_Rsettle;
    Diag_R_DNRA(k)   = sum_R_DNRA;

    Diag_Ldep_NH4(k) = sum_Ldep_NH4;
    Diag_Ldep_NO3(k) = sum_Ldep_NO3;

end

% Convert mass [kg] back to concentration [mg/L]

results.Month = modelMonths.Month;
results.NH4_mgL = NH4 ./ modelMonths.Storage_m3 * 1e3;
results.NO3_mgL = NO3 ./ modelMonths.Storage_m3 * 1e3;
results.ON_mgL  = ON  ./ modelMonths.Storage_m3 * 1e3;

results.TKN_mgL = results.NH4_mgL + results.ON_mgL;
results.DIN_mgL = results.NH4_mgL + results.NO3_mgL;
results.TN_mgL  = results.NH4_mgL + results.NO3_mgL + results.ON_mgL;

% Monthly diagnostics [kg/month]
results.Lin_NH4_kg    = Diag_Lin_NH4;
results.Lin_NO3_kg    = Diag_Lin_NO3;
results.Lin_ON_kg     = Diag_Lin_ON;

results.Lout_NH4_kg   = Diag_Lout_NH4;
results.Lout_NO3_kg   = Diag_Lout_NO3;
results.Lout_ON_kg    = Diag_Lout_ON;

results.Rmin_kg       = Diag_Rmin;
results.Rnit_kg       = Diag_Rnit;
results.Rden_kg       = Diag_Rden;
results.RuptNH4_kg    = Diag_RuptNH4;
results.RuptNO3_kg    = Diag_RuptNO3;
results.Rsettle_kg    = Diag_Rsettle;
results.R_DNRA_kg     = Diag_R_DNRA;

results.Ldep_NH4_kg   = Diag_Ldep_NH4;
results.Ldep_NO3_kg   = Diag_Ldep_NO3;
end