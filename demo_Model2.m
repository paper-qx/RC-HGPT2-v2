%% demo_Model2.m - Standalone demo script for RC-HGPT2 (v2.0) / Model 2
% Formula: Tm_H + a2 + b2*(Ts-Ts_H)
%       + c2*cos(d)+d2*sin(d)       annual    d = 2*pi*doy/365.25
%       + e2*cos(2d)+f2*sin(2d)    semiannual
%       + g2*cos(u)+h2*sin(u)      diurnal   u = 2*pi*hour/24, hour MUST be UTC
% Requires (same folder): Model2.m + Model2_coeff.mat (Lat, Lon, Model2a2..Model2h2)
% Author: [Jiayi Cheng]   Date: 2026
clear; clc;

%% ---- Locate its own coefficient file ----
here = fileparts(mfilename('fullpath'));
d = dir(fullfile(here, 'Model2_coeff*.mat'));
if isempty(d), d = dir(fullfile(pwd, 'Model2_coeff*.mat')); end
hit = d(~[d.isdir]);
assert(~isempty(hit), 'demo_Model2: no Model2_coeff*.mat found in the script folder');
coef_mat = fullfile(hit(1).folder, hit(1).name);
fprintf('Coefficient file: %s\n', coef_mat);

S = load(coef_mat);
names = {'Model2a2','Model2b2','Model2c2','Model2d2', ...
         'Model2e2','Model2f2','Model2g2','Model2h2'};
need = [{'Lat','Lon'}, names];
miss = need(~isfield(S, need));
assert(isempty(miss), 'demo_Model2: missing field(s): %s', strjoin(miss', ', '));

%% ---- Ascending axes + synchronous reordering (consistent with Model2.m) ----
lat0 = S.Lat(:,1);   lon0 = S.Lon(1,:)';
[LatAx, ia] = sort(lat0, 'ascend');
[LonAx, ib] = sort(lon0, 'ascend');
reorder = @(F) F(ia, ib);
nLat = numel(LatAx);  nLon = numel(LonAx);

fprintf('Grid coverage: %.2f~%.2f N, %.2f~%.2f E  (%d x %d)\n', ...
    LatAx(1), LatAx(end), LonAx(1), LonAx(end), nLat, nLon);
for k = 1:numel(names)
    F = reorder(S.(names{k}));
    fprintf('  %-10s %.4f ~ %.4f   NaN=%d\n', ...
        names{k}, min(F(:)), max(F(:)), nnz(isnan(F)));
end
fprintf('\n');

%% ---- Clear persistent cache to force reloading the current .mat ----
clear Model2
fprintf('=== Model2 Demo (RC-HGPT2 v2.0) ===\n\n');

%% Example 1
lat=40.00;  lon=100.00;
Ts=285.0;   Ts_H=283.5;   Tm_H=275.0;
doy=1;      hour=0;                    % UTC
Tm1 = Model2(lat, lon, Ts, Ts_H, Tm_H, doy, hour);
fprintf('  Ex1 (40.00N,100.00E, doy=1, 00UTC)  Tm = %.4f K\n', Tm1);

%% Example 2
lat=34.75;  lon=113.50;
Ts=288.0;   Ts_H=286.0;   Tm_H=278.0;
doy=38;     hour=12;
Tm2 = Model2(lat, lon, Ts, Ts_H, Tm_H, doy, hour);
fprintf('  Ex2 (34.75N,113.50E, doy=38,12UTC)  Tm = %.4f K\n\n', Tm2);
