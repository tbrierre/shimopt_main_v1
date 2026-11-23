function [out, scales, col_norms] = generate_spherical_harmonics_recursive(nmax, X, Y, Z, norm_mode)
%GENERATE_SPHERICAL_HARMONICS_RECURSIVE
% Solid spherical harmonic basis on a list of points, built by a single
% recursive sweep instead of one independent Legendre climb per (n,m).
%
%   [out, scales, col_norms] = generate_spherical_harmonics_recursive(nmax, X, Y, Z)
%   [...] = generate_spherical_harmonics_recursive(nmax, X, Y, Z, 'none')
%
%   nmax      : maximum order (all orders 0:nmax are returned)
%   X,Y,Z     : coordinate VECTORS of the target points, in metres
%   norm_mode : column scaling, default 'rri'
%                 'rri'  - RRI convention, matching leg_rec_harmonic_cz with
%                          rri_norm = factorial(n+m+1)/factorial(n-m)/ffactorial(2*m)
%                 'none' - no scaling; columns are the 4pi-normalised
%                          (geodesy convention) solid harmonics as produced
%                          by the recursion. Best conditioned of the three
%                          in practice.
%                 'unit' - each column scaled to unit 2-norm
%
%   out       : [npoints x (nmax+1)^2]. Column for (n,m) at index
%               n^2+n+m+1 (n outer, m = -n:n).
%   scales    : [1 x nTerms] the factor applied to each column
%   col_norms : [1 x nTerms] resulting column 2-norms, for diagnostics
%
% Column scaling does not change the fitted field or the residual -- it is a
% diagonal transform, so it only rescales the coefficients. Use 'none' or
% 'unit' if conditioning matters, 'rri' if you need coefficients in the same
% convention as previously saved results.
%
% NUMERICS
%   Order n is built from orders n-1 and n-2, so the basis costs O(nmax^2)
%   per point rather than O(nmax^3).
%
%   The sweep runs on fully normalised (4pi / geodesy) associated Legendre
%   functions, whose recursion coefficients are square roots of small
%   integer ratios -- nothing overflows. The RRI scale, when requested, is
%   applied per column and evaluated in log space with gammaln.
%
%   This matters: factorial(n+m+1) is Inf for n+m+1 > 170, which produced
%   NaN columns at nmax = 90 in the direct implementation. The COMBINATION
%   of factorials is well behaved (~9e-4 at n = m = 90); only the individual
%   terms overflow. gammaln evaluates it exactly.
%
%   Coordinates are scaled so max(r) = 1, keeping r^n bounded.

if nargin < 5 || isempty(norm_mode), norm_mode = 'rri'; end
norm_mode = validatestring(norm_mode, {'rri','none','unit'});

X = X(:);  Y = Y(:);  Z = Z(:);
if ~isequal(numel(X), numel(Y), numel(Z))
    error('sh:sizeMismatch','X, Y, Z must have the same length (%d, %d, %d).', ...
        numel(X), numel(Y), numel(Z));
end

npts   = numel(X);
nTerms = (nmax+1)^2;

gb = npts * nTerms * 8 / 2^30;
fprintf('sh basis: %d points x %d terms = %.1f GB (norm: %s)\n', ...
    npts, nTerms, gb, norm_mode);
if gb > 32
    warning('sh:largeAlloc', ...
        ['Basis needs %.1f GB. Consider subsampling target points ' ...
         '(%d points for %d unknowns) or lowering nmax.'], gb, npts, nTerms);
end

% --- geometry, radius scaled so r <= 1 -----------------------------------
r     = sqrt(X.^2 + Y.^2 + Z.^2);
r_max = max(r);
if r_max == 0, error('sh:degenerate','All points are at the origin.'); end
r = r / r_max;

t = ones(npts,1);                 % cos(theta)
nzr = r > 0;
t(nzr) = (Z(nzr)/r_max) ./ r(nzr);
t = max(-1, min(1, t));           % guard round-off outside [-1,1]
s = sqrt(max(0, 1 - t.^2));       % sin(theta)

cphi = ones(npts,1);  sphi = zeros(npts,1);
rho  = hypot(X, Y);
nzp  = rho > 0;
cphi(nzp) = X(nzp) ./ rho(nzp);
sphi(nzp) = Y(nzp) ./ rho(nzp);

out    = zeros(npts, nTerms);
scales = ones(1, nTerms);

use_rri = strcmp(norm_mode, 'rri');

% --- the sweep ----------------------------------------------------------
Pmm = ones(npts, 1);              % normalised P_00 = 1
cm  = ones(npts, 1);              % cos(0*phi)
sm  = zeros(npts, 1);             % sin(0*phi)

for m = 0:nmax

    if m == 1
        Pmm = sqrt(3) * s .* Pmm;                    % extra sqrt(2) at m=0->1
    elseif m >= 2
        Pmm = sqrt((2*m+1)/(2*m)) * s .* Pmm;
    end

    if m >= 1
        tmp = cm .* cphi - sm .* sphi;               % cos(m*phi)
        sm  = sm .* cphi + cm .* sphi;               % sin(m*phi)
        cm  = tmp;
    end

    Pprev1 = zeros(npts, 1);                         % P_{n-1,m}
    Pprev2 = zeros(npts, 1);                         % P_{n-2,m}
    rn     = r.^m;

    for n = m:nmax

        if n == m
            P = Pmm;
        else
            a = sqrt( (2*n-1)*(2*n+1) / ((n-m)*(n+m)) );
            % b vanishes at n = m+1 since (n-m-1) = 0, so no special case
            b = sqrt( (2*n+1)*(n+m-1)*(n-m-1) / ((n-m)*(n+m)*(2*n-3)) );
            P = a * (t .* Pprev1) - b * Pprev2;
        end

        if use_rri
            sc = rri_scale(n, m);
        else
            sc = 1;
        end

        base = (sc * rn) .* P;

        idx_c = n^2 + n + m + 1;
        out(:, idx_c) = base .* cm;                  % cosine term
        scales(idx_c) = sc;

        if m > 0
            idx_s = n^2 + n - m + 1;
            out(:, idx_s) = base .* sm;              % sine term
            scales(idx_s) = sc;
        end

        Pprev2 = Pprev1;
        Pprev1 = P;
        rn     = rn .* r;
    end
end

% --- optional unit-norm rescaling ---------------------------------------
col_norms = sqrt(sum(out.^2, 1));

if strcmp(norm_mode, 'unit')
    nz = col_norms > 0;
    out(:, nz) = out(:, nz) ./ col_norms(nz);
    scales(nz) = scales(nz) ./ col_norms(nz);
    col_norms  = sqrt(sum(out.^2, 1));
end

% --- diagnostics --------------------------------------------------------
bad = find(any(~isfinite(out), 1));
if ~isempty(bad)
    warning('sh:nonFinite','%d columns contain non-finite values.', numel(bad));
end

dead = find(col_norms == 0);
if ~isempty(dead)
    warning('sh:zeroColumns','%d columns are identically zero.', numel(dead));
end

end

% -------------------------------------------------------------------------
function sc = rri_scale(n, m)
% Takes a 4pi-normalised ALF to the RRI solid harmonic convention:

if m == 0
    log_two_minus_delta = 0;              % (2 - delta_m0) = 1
else
    log_two_minus_delta = log(2);         % (2 - delta_m0) = 2
end

log_N = 0.5 * ( log_two_minus_delta + log(2*n+1) ...
                + gammaln(n-m+1) - gammaln(n+m+1) );

log_rri = gammaln(n+m+2) - gammaln(n-m+1) - ( m*log(2) + gammaln(m+1) );

sc = (-1)^m * (n+m+1) * exp( -log_N - log_rri );
end