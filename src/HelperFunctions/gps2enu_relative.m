
function [xEast, yNorth, zUp] = gps2enu_relative(lat, lon, h)
    % lat, lon in degrees
    % h in meters (optional)
    
    if nargin < 3
        h = zeros(size(lat));
    end
    
    % WGS84 constants
    a = 6378137;            % semi-major axis
    f = 1 / 298.257223563;
    e2 = f * (2 - f);
    
    % Reference point (first sample)
    lat0 = deg2rad(lat(1));
    lon0 = deg2rad(lon(1));
    h0   = h(1);
    
    % Convert reference to ECEF
    N0 = a / sqrt(1 - e2 * sin(lat0)^2);
    x0 = (N0 + h0) * cos(lat0) * cos(lon0);
    y0 = (N0 + h0) * cos(lat0) * sin(lon0);
    z0 = (N0 * (1 - e2) + h0) * sin(lat0);
    
    % Preallocate
    xEast  = zeros(size(lat));
    yNorth = zeros(size(lat));
    zUp    = zeros(size(lat));
    
    for i = 1:numel(lat)
        lat_i = deg2rad(lat(i));
        lon_i = deg2rad(lon(i));
        h_i   = h(i);
    
        Ni = a / sqrt(1 - e2 * sin(lat_i)^2);
    
        xi = (Ni + h_i) * cos(lat_i) * cos(lon_i);
        yi = (Ni + h_i) * cos(lat_i) * sin(lon_i);
        zi = (Ni * (1 - e2) + h_i) * sin(lat_i);
    
        dx = xi - x0;
        dy = yi - y0;
        dz = zi - z0;
    
        % ECEF → ENU rotation
        R = [-sin(lon0),              cos(lon0),             0;
             -sin(lat0)*cos(lon0), -sin(lat0)*sin(lon0), cos(lat0);
              cos(lat0)*cos(lon0),  cos(lat0)*sin(lon0), sin(lat0)];
    
        enu = R * [dx; dy; dz];
    
        xEast(i)  = enu(1);
        yNorth(i) = enu(2);
        zUp(i)    = enu(3);
    end
end
