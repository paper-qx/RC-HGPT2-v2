function Tm = Model2(lat, lon, Ts, Ts_H, Tm_H, doy, hour)
%MODEL2  RC-HGPT2 (v2.0) / Model 2 - Ts correction + annual/semiannual/diurnal Fourier terms
%   Tm = Model2(lat, lon, Ts, Ts_H, Tm_H, doy, hour)
%
%   Model2_coeff.mat (same folder as this file), containing
%       Lat, Lon (153x281) 
%       Model2a2 ... Model2h2 (8 fields, 153x281 double)
%   Formula: Tm_H + a2 + b2*dTs
%         + c2*cos(d) + d2*sin(d)       annual
%         + e2*cos(2d)+ f2*sin(2d)     semiannual
%         + g2*cos(u) + h2*sin(u)      diurnal (no semidiurnal term)
%   doy: 1-365/366; hour: UTC 0-23 (BJT/UTC+8 input must be shifted as a
%        whole datetime with doy rolled over accordingly)
% -------------------------------------------------------------------------
persistent C
if isempty(C), C = load_own_coeffs(); end

d = 2*pi*doy/365.25;
u = 2*pi*hour/24;                 % hour MUST be UTC
t = struct('cd1',cos(d),  'sd1',sin(d),  ...
           'cd2',cos(2*d),'sd2',sin(2*d), ...
           'ch1',cos(u),  'sh1',sin(u));   % computed once, shared by the 4 grid points

[V1,V2,V3,V4,B1,B2,L1,L2] = four_grid_values(C, lat, lon, Ts, Ts_H, Tm_H, t);
Tm = bilinear(lat, lon, V1,V2,V3,V4, B1,B2,L1,L2);
end

% ========================================================================
function C = load_own_coeffs()
    f = 'Model2_coeff.mat';
    if exist(f,'file') ~= 2
        f = fullfile(fileparts(mfilename('fullpath')), f);
    end
    assert(exist(f,'file')==2, 'Model2: file not found: %s', f);
    S = load(f);
    
    names = {'Model2a2','Model2b2','Model2c2','Model2d2', ...
             'Model2e2','Model2f2','Model2g2','Model2h2'};
    miss = names(~isfield(S, names));
    assert(isempty(miss), 'Model2: %s is missing field(s): %s', f, strjoin(miss', ', '));

    [latA, lonA] = get_axes(S);
    coef = zeros(numel(latA), numel(lonA), 8, 'double');
    for k = 1:8, coef(:,:,k) = S.(names{k}); end
    [latA, oi] = sort(latA(:), 'ascend');  coef = coef(oi,:,:);
    [lonA, oj] = sort(lonA(:), 'ascend');  coef = coef(:,oj,:);
    C = struct('lat_range',latA, 'lon_range',lonA, 'coeffs',coef);
end

function V = grid_value(C, li, lj, Ts, Ts_H, Tm_H, t)
    c = squeeze(C.coeffs(li, lj, :));
    if any(~isfinite(c)), V = NaN; return; end
    V = Tm_H + c(1) + c(2)*(Ts - Ts_H) ...
        + c(3)*t.cd1 + c(4)*t.sd1 ...   % annual
        + c(5)*t.cd2 + c(6)*t.sd2 ...   % semiannual
        + c(7)*t.ch1 + c(8)*t.sh1;      % diurnal
end

function [latA, lonA] = get_axes(S)
    if isfield(S,'lat_range'), latA = S.lat_range(:);
    else
        assert(isfield(S,'Lat'), 'Model2: missing Lat/lat_range');
        L = S.Lat;
        if size(L,2) > 1, latA = L(:,1); else, latA = L(:); end
    end
    if isfield(S,'lon_range'), lonA = S.lon_range(:);
    else
        assert(isfield(S,'Lon'), 'Model2: missing Lon/lon_range');
        L = S.Lon;
        if size(L,2) > 1, lonA = L(1,:)'; else, lonA = L(:); end
    end
end

function [V1,V2,V3,V4,B1,B2,L1,L2] = four_grid_values(C, lat, lon, Ts, Ts_H, Tm_H, t)
    latA = C.lat_range;  lonA = C.lon_range;
    if lat < latA(1) || lat > latA(end) || lon < lonA(1) || lon > lonA(end)
        warning('Model2: (%.3f,%.3f) outside coefficient domain [%.2f~%.2f N, %.2f~%.2f E]; clamped to boundary', ...
            lat, lon, latA(1), latA(end), lonA(1), lonA(end));
        lat = min(max(lat, latA(1)), latA(end));
        lon = min(max(lon, lonA(1)), lonA(end));
    end
    [~, i1] = min(abs(latA - lat));
    [~, j1] = min(abs(lonA - lon));
    if latA(i1) <= lat, i2 = min(i1+1, numel(latA));
    else,               i2 = i1;  i1 = max(i2-1, 1);  end
    if lonA(j1) <= lon, j2 = min(j1+1, numel(lonA));
    else,               j2 = j1;  j1 = max(j2-1, 1);  end
    B1 = latA(i1);  B2 = latA(i2);  L1 = lonA(j1);  L2 = lonA(j2);

    V1 = grid_value(C, i1, j1, Ts, Ts_H, Tm_H, t);
    V2 = grid_value(C, i1, j2, Ts, Ts_H, Tm_H, t);
    V3 = grid_value(C, i2, j1, Ts, Ts_H, Tm_H, t);
    V4 = grid_value(C, i2, j2, Ts, Ts_H, Tm_H, t);
end

function Tm = bilinear(lat, lon, V1,V2,V3,V4, B1,B2,L1,L2)
    if any(isnan([V1 V2 V3 V4])), Tm = NaN; return; end
    if B1==B2 && L1==L2
        Tm = V1;
    elseif B1==B2
        Tm = ((L2-lon)*V1 + (lon-L1)*V2) / (L2-L1);
    elseif L1==L2
        Tm = ((B2-lat)*V1 + (lat-B1)*V3) / (B2-B1);
    else
        Tm = ((B2-lat)*(L2-lon)*V1 + (B2-lat)*(lon-L1)*V2 + ...
              (lat-B1)*(L2-lon)*V3 + (lat-B1)*(lon-L1)*V4) / ((B2-B1)*(L2-L1));
    end
end