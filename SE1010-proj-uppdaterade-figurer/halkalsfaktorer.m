function Kt = halkalsfaktorer(D,diameterkvot,rho1)
% HALKALSFAKTORER  Formfaktorer K_t i hålkälen vid dimensionsövergången.
%   Kt = halkalsfaktorer(D, diameterkvot, rho1) ger [Kt_N Kt_b Kt_T]
%   för axiallast, böjning och vridning vid stordiametern D [m],
%   d/D = diameterkvot och kälradien rho1 [m].
%   Används av lastfall A, B och C, så att alla K_t kommer från samma källa.
    % Böjning och vridning: linjär interpolation i RoyMechs stegaxeltabeller.
    dd = 1/diameterkvot;
    assert(dd >= 1.5 && dd <= 2.0, 'Kt-tabellerna omfattar 1,5 <= D/d <= 2,0.');
    rd = min(0.25,max(0.02,rho1/(diameterkvot*D)));
    rd_b = [0.02 0.03 0.04 0.05 0.08 0.10 0.15 0.20 0.25];
    tabell_b = [2.90 2.52 2.30 2.13 1.84 1.72 1.54 1.43 1.35; ...
                3.17 2.71 2.42 2.25 1.92 1.78 1.58 1.46 1.36];
    rd_T = [0.02 0.03 0.05 0.07 0.10 0.15 0.20 0.30];
    tabell_T = [2.20 1.92 1.62 1.47 1.36 1.25 1.20 1.14; ...
                2.30 2.05 1.75 1.60 1.45 1.30 1.24 1.16; ...
                2.55 2.15 1.75 1.60 1.45 1.31 1.24 1.16];
    Kt_b = interp2(rd_b,[1.5 2.0],tabell_b,rd,dd);
    Kt_T = interp2(rd_T,[1.5 1.75 2.0],tabell_T,rd,dd);

    % Axiallast: Roark, tabell 6-1, del III, fall 2a.
    steghojd = (D-diameterkvot*D)/2;
    hr = steghojd/rho1;
    rot = sqrt(hr);
    if hr <= 2
        koeff = [0.926+1.157*rot-0.099*hr, 0.012-3.036*rot+0.961*hr, ...
                 -0.302+3.977*rot-1.744*hr, 0.365-2.098*rot+0.878*hr];
    else
        koeff = [1.200+0.860*rot-0.022*hr, -1.805-0.346*rot-0.038*hr, ...
                 2.198-0.486*rot+0.165*hr, -0.593-0.028*rot-0.106*hr];
    end
    Kt_N = polyval(fliplr(koeff),2*steghojd/D);
    Kt = [Kt_N Kt_b Kt_T];
end
