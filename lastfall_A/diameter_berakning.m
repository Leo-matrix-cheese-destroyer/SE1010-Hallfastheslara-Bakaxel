run snittstorheter_lastfall_a.m



% Först definiera maximal böjmoment och vridmoment vid
% dimensionsövergången.
%-------------------------------------------------------------------%
My_max = My(b1);
Mz_max = Mz(b1);
Mv_max = F_D*dh/4;



%Formfaktorerna K_tb (böjning) och K_tT (vridning) beror på diametern
%genom rho1/d. De läses av med halkalsfaktorer och Newton körs om med de
%nya faktorerna tills diametern inte ändras längre.
%--------------------------------------------------------------------%
Mb_max = sqrt(My_max^2 + Mz_max^2);

Diameter = 0.04;
for iter = 1:50
    Kt = halkalsfaktorer(Diameter, 0.6, rho1);   % [K_tN K_tb K_tT]
    K_tb_a = Kt(2);  K_tT_a = Kt(3);

    sigma_max = @(D) K_tb_a * 32*Mb_max/(pi*(0.6*D)^3); %Maximal dragspänning vid dimensionsövergången
    d_sigma_max = @(D) -3 * K_tb_a *32*Mb_max / (pi * 0.6^3 * D^4); %Derivata m.a.p D

    tau_max = @(D) K_tT_a * 16*Mv_max/(pi*(0.6*D)^3); %Maximal skjuvspänning vid dimensionsövergången
    d_tau_max = @(D) -3 * K_tT_a * 16*Mv_max/(pi*0.6^3*D^4);

    %Effektivspänningen kombinerar drag och skjuvspänning
    effektivspanning = @(D) sqrt(sigma_max(D)^2 + 3*tau_max(D)^2); %Maximal effektivspänning vid dimensionsövergången

    g_pl = @(D) effektivspanning(D) - sigma_s/ns;
    dg_pl = @(D) 1/2*(sigma_max(D)^2+3*tau_max(D)^2)^(-1/2)*(2*sigma_max(D)*d_sigma_max(D) + 6*tau_max(D)*d_tau_max(D));

    D_ny = newton(g_pl, dg_pl, Diameter, 10^-10, 15);
    if abs(D_ny - Diameter) < 1e-9
        Diameter = D_ny; break
    end
    Diameter = D_ny;
end
Kt = halkalsfaktorer(Diameter, 0.6, rho1);
K_tb_a = Kt(2);  K_tT_a = Kt(3);


%Nu ska Diametern dimensioneras med avseende på utmattningen också. Den
%största diametern väljs. K_f beror på K_tb och därmed på diametern.
%-----------------------------------------------------------------------%
sigma_utm = @(D) 32*Mb_max / (pi * (0.6*D)^3); %Tar bara hänsyn till böjspänningar, ingen effektivspänning
d_sigma_utm = @(D) -3 * 32*Mb_max / (pi * 0.6^3 * D^4); %Derivatan
dg_utm = @(D) d_sigma_utm(D); %Derivatan för g_utm

Diameter_utmattning = Diameter;
for iter = 1:50
    Kt = halkalsfaktorer(Diameter_utmattning, 0.6, rho1);
    K_tb_utm_a = Kt(2);
    K_f_a = 1 + q*(K_tb_utm_a - 1);                 % Anvisningsfaktor
    sigma_ok_utm = sigma_u/(K_f_a*nu); %Enligt formel 25.2 och 25.3. Tillåten nominell böjspänning.

    g_utm = @(D) sigma_utm(D) - sigma_ok_utm; %För att göra newton
    D_ny = newton(g_utm, dg_utm, Diameter_utmattning, 10^-10, 15);
    if abs(D_ny - Diameter_utmattning) < 1e-9
        Diameter_utmattning = D_ny; break
    end
    Diameter_utmattning = D_ny;
end
Kt = halkalsfaktorer(Diameter_utmattning, 0.6, rho1);
K_tb_utm_a = Kt(2);  K_f_a = 1 + q*(K_tb_utm_a - 1);

fprintf("Lastfall A, plasticering: D = %.2f mm, d = %.2f mm (K_tb = %.3f, K_tT = %.3f)\n", ...
    Diameter*1000, 0.6*Diameter*1000, K_tb_a, K_tT_a)
fprintf("Lastfall A, utmattning:   D = %.2f mm, d = %.2f mm (K_tb = %.3f, K_f = %.3f)\n", ...
    Diameter_utmattning*1000, 0.6*Diameter_utmattning*1000, K_tb_utm_a, K_f_a)
