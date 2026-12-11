%%%% Lastfall b

% Parametrar
% Anger deras belopp och är snittet av parameterintervallet
% När bara belopp anges behöver man vara konsekvent med tecken i ekvationerna

run konstanter.m

%% Normalkraft bakhjulen - Punkt I

FL = 0.5 * rho_luft * c * A * v_b^2;                                % Luftmotstånd

Nb = (FL*(h1+h) + m*g*df - m*a2*h) / (db + df);                     % Normalkraft för båda bakhjul 
Nb1 = Nb / 2;                                                       % Normalkraft för 1 hjul

%% Tvär- och Lagerkrafter

% y-led
FB = m*a2 - FL;                                                     % Bromskraft vid hjulens kontakt med underlag (Stort B)
FB1 = FB / 2;                                                       % För ett hjul

Fb = dh*FB / (2*rb);                                                % Kraft från bromsskivor 
Fb1 = Fb / 2;                                                       % För en bromsskiva

Ry = Fb + FB;                                                       % Total lagerkraft
Ry1 = Ry / 2;                                                       % För ett lager

% z-led
Rz = Nb;                                                            % Lagerkraft vertikalt
Rz1 = Nb1;

%% Normalspänningsdiagram

% x = [0 L];
% normalStress = [0 0];                                               % Finns ingen normalkraft i lastfall b
% 
% figure('Name', 'Lastfall b');                                       
% tiledlayout(3, 2);                                                  % Skapar en plotmatris med form 3x2
% 
% nexttile; plot(x, normalStress, "b-"); grid on; title("Normalkrafter");
% ylabel('Kraft [N]'); xlabel('x [m]');

%% Tvärkraftsdiagram

% y-led
xPositions = linspace(0, L, round(L*1000)+1);                                % Antal steg = L*1000 så att steglängd är 1 mm
shearForceY = -FB1 + -Fb1 *(xPositions>=bb) + Ry1 *(xPositions>=b1) + Ry1 *(xPositions>=L-b1) - Fb1 *(xPositions>=L-bb) - FB1 * (xPositions==L);
                          % ^^^^^^^^^^^^^ Gör att termen endast appliceras när villkoret uppfylls

% Figur a: snittstorheter (tre diagram under varandra)
fig_a = figure('Name', 'Lastfall b - snittstorheter', 'Units', 'centimeters', 'Position', [2 2 16 20]);
set(fig_a, 'DefaultLineLineWidth', 1.5, 'DefaultAxesFontSize', 10);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile;  hold on; 
plot(xPositions, shearForceY, "b"); 
title("Tvärkrafter"); ylabel('Tvärkraft [N]'); 
xlabel('x [m]'); grid on;

% z-led
shearForceZ = Nb1 - Rz1 *(xPositions>=b1) - Rz1 *(xPositions>=L-b1) + Nb1 *(xPositions==L);

plot(xPositions, shearForceZ, "r");


% Resultanttvärkraft
shearForceYZ = hypot(shearForceY, shearForceZ);                     % Total tvärkraft

plot(xPositions, shearForceYZ, 'g--');
legend("V_{y}", "V_{z}", 'V_{res}', 'Location', 'eastoutside');

%% Böjmomentsdiagram

bendingmomentY = Nb1*xPositions - Rz1*max(0,xPositions-b1) - Rz1*max(0,xPositions-(L-b1));
bendingmomentZ = -FB1*xPositions - Fb1*max(0,xPositions-bb) ...
                + Ry1*max(0,xPositions-b1) + Ry1*max(0,xPositions-(L-b1)) ...
                - Fb1*max(0,xPositions-(L-bb));
                
bendingTotal = hypot(bendingmomentY, bendingmomentZ);               % Resulterande böjmoment     

nexttile; hold on;
plot(xPositions, bendingmomentY, "b");
plot(xPositions, bendingmomentZ, "r");
plot(xPositions, bendingTotal, "g--");
title("Böjmoment"); ylabel("Böjmoment [Nm]"); xlabel("x [m]");
legend("M_{y}", "M_{z}", 'M_{b}', 'Location', 'eastoutside'); grid on;

%% Vridmomentsdiagram

torque = -FB1*dh/2 + Fb1*rb * (xPositions>=bb) + Fb1*rb * (xPositions>=L-bb) - FB1*dh/2 * (xPositions>=L);  
% Vridmoment från däcken är negativ m.a.p x-axeln och från bromsskivorna motsatt

nexttile; plot(xPositions, torque, 'b'); grid on; title('Vridmoment');
xlabel('x [m]'); ylabel('T_x [Nm]');


%% Nominella spänningar - Punkt II
D_guess = 0.050;
i_1 = round(b1*1000)+1; i_2 = round((L-b1)*1000)+1; i_3 = round(L*1000)+1;    % Indexgränserna för olika sektioner
xPos = [xPositions(1:i_1), xPositions(i_1:i_2), xPositions(i_2:i_3)];   % I punkterna b1 och L-b1 vill jag ha två värden fårn lilla och stora axeln

% Böjspänning
sigma_b = 32/pi/D_guess^3*[bendingTotal(1:i_1)/0.6^3, bendingTotal(i_1:i_2), bendingTotal(i_2:i_3)/0.6^3];  % Spänning_b = My/I (y är radien på axeln)

% Vridskjuvspänning
tau_T = 16/pi/D_guess^3*[torque(1:i_1)/0.6^3, torque(i_1:i_2), torque(i_2:i_3)/0.6^3]; % Spänning_T = Tr/J (r är radien på axeln)

% Böjskjuvspänning
tau_V = 16/3/pi/D_guess^2*[shearForceYZ(1:i_1)/0.6^2, shearForceYZ(i_1:i_2), shearForceYZ(i_2:i_3)/0.6^2]; % Spänning_V =  

% OBS! Böjspänning och Vridskjuvspänning är för axelns ytteryta och Böjskjuvspänning för axelns centrum

% Figur b: spänningar i MPa (tre diagram under varandra)
fig_b = figure('Name', 'Lastfall b - spänningar', 'Units', 'centimeters', 'Position', [2 2 16 20]);
set(fig_b, 'DefaultLineLineWidth', 1.5, 'DefaultAxesFontSize', 10);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile; hold on;
plot(xPos, abs(sigma_b)/1e6, 'b'); plot(xPos, abs(tau_T)/1e6, 'r'); plot(xPos, abs(tau_V)/1e6, 'g');
title(sprintf('Nominella spänningar vid D = %.0f mm', D_guess*1000)); grid on; ylim([0, max(abs(sigma_b))*1.15/1e6]);
xlabel('x [m]'); ylabel('Spänning [MPa]'); legend('Böjspänning','Vridskjuvspänning','Böjskjuvspänning', 'Location', 'eastoutside');

%% Nominell Effektivspänning - Beräkna diameter då spänningskoncentrationer ej beaktas

% Beräkna diameter för nominell effektivspänning m.a.p axelns ytteryta
sigma_allowed = sigma_s / ns;                                       % Spänningsgränsen med säkerhetsfaktor mot plastisk deformation
 
D_nom = (32/(pi*sigma_allowed)/0.6^3 * sqrt(bendingTotal(i_1).^2 + 3/4*torque(i_1).^2))^(1/3);  % Beräknar stordiametern

% Faktor nominell effektivspänning på lilla axeln (von Mises) (Första sektionen)                           
S1 = 32/(pi*(D_nom*0.6)^3)* sqrt(bendingTotal(1:i_1).^2 + 3/4*torque(1:i_1).^2);       

% Faktor nominell effektivspänning på stora axeln (Andra sektionen)
S2 = 32/(pi*(D_nom)^3) * sqrt(bendingTotal(i_1:i_2).^2 + 3/4*torque(i_1:i_2).^2);

% Faktor nominell effektivspänning på lilla axeln (Tredje sektionen)
S3 = 32/(pi*(D_nom*0.6)^3) * sqrt(bendingTotal(i_2:i_3).^2 + 3/4*torque(i_2:i_3).^2);

% Nominell effektivspänningsdiagram
sigma_nom = [S1, S2, S3];

nexttile; hold on; grid on;
plot(xPos, sigma_nom/1e6, 'g-');


%% Effektivspänning - Beräkna diameter med spänningskoncentrationer - Punkt III o IV

% Beräkna spänningskoncentrationsfaktor Ktb och KtT
% d = (32/pi/sigma_allowed/0.6^3*sqrt((K_tb_b*bendingTotal(i_1))^2 + 3/4*(K_tT_b * torque(i_1))^2))^(1/3);
% disp(d*1000)
% disp(d*1000*0.6)

% Beräkna Diameter
% K_tb och K_tT beror på D (genom rho1/d). Formeln upprepas därför med nya
% formfaktorer tills diametern inte ändras längre.
D_eff = D_guess;                                                    % Startgissning
for iter = 1:50
    Kt = halkalsfaktorer(D_eff, 0.6, rho1);                         % [K_tN K_tb K_tT]
    K_tb_b = Kt(2);  K_tT_b = Kt(3);
    D_ny = (32/pi/sigma_allowed/0.6^3*sqrt((K_tb_b*bendingTotal(i_1))^2 + 3/4*(K_tT_b * torque(i_1))^2))^(1/3); % Omskrivning av lokal von Mises - Kollar vid lager
    if abs(D_ny - D_eff) < 1e-9
        D_eff = D_ny; break
    end
    D_eff = D_ny;
end
Kt = halkalsfaktorer(D_eff, 0.6, rho1);                             % Formfaktorer vid slutlig diameter
K_tb_b = Kt(2);  K_tT_b = Kt(3);

conc_stress = 32/pi/(0.6*D_eff)^3*sqrt((K_tb_b*bendingTotal(i_1))^2 + 3/4*(K_tT_b * torque(i_1))^2);

% Effektivspänningsdiagram
S1 = 32/pi/(0.6*D_eff)^3*sqrt((bendingTotal(1:i_1)).^2 + 3/4*torque(1:i_1).^2);       % Nominell effektivspänning på första sektionen
S1(end) = conc_stress;                                                            % Vid lager är spänningskoncentrationen

S2 = 32/pi/D_eff^3*sqrt(bendingTotal(i_1:i_2).^2 + 3/4*torque(i_1:i_2).^2);

S3 = 32/pi/(0.6*D_eff)^3*sqrt(bendingTotal(i_2:i_3).^2 + 3/4*torque(i_2:i_3).^2);
S3(1) = conc_stress;

plot(xPos, [S1, S2, S3]/1e6, 'm--');
yline(sigma_allowed/1e6, 'r--'); ylim([0 sigma_allowed*1.15/1e6]);
title('Effektivspänning'); xlabel('x [m]'); ylabel('\sigma_{eff} [MPa]');
legend(sprintf('Nominell, D = %.2f mm', D_nom*1000), sprintf('Med K_t, D = %.2f mm', D_eff*1000), 'Tillåten', 'Location', 'eastoutside');

fprintf("Stordiameter koncentrationsfaktor\n")
disp(D_eff*1000)
fprintf("Lilldiameter koncentrationsfaktor\n")
disp(D_eff*0.6*1000)
fprintf("Formfaktorer vid D_eff: K_tb = %.3f, K_tT = %.3f\n", K_tb_b, K_tT_b)

%% Utmattningsanalys - Roterande Böjning - Punkt V
sigma_fatigue_allowed = sigma_u / nu;                       % Gräns för roterande böjmomentsspänning innan utmattning

% Beräkna Anvisningsfaktorn Kf
% d = (K_f_b*32/(sigma_fatigue_allowed*pi)*bendingTotal(i_1))^(1/3);
% disp(d/0.6*1000)
% disp(d*1000)

% Nominell roterande böjspänning
d_fat_nom = max((32/(sigma_fatigue_allowed*pi)*bendingTotal(1:i_2)).^(1/3));
D_fat_nom = d_fat_nom / 0.6;

% Roterande böjningspänning med anvisningseffekt
% K_f beror på K_tb och därmed på diametern, så formeln upprepas.
d_fat = 0.6*D_guess;                                        % Startgissning (lilla diametern)
for iter = 1:50
    Kt = halkalsfaktorer(d_fat/0.6, 0.6, rho1);
    K_tb_utm_b = Kt(2);
    K_f_b = 1 + q*(K_tb_utm_b - 1);                         % Anvisningsfaktorn
    d_ny = (K_f_b*32/(sigma_fatigue_allowed*pi)*bendingTotal(i_1))^(1/3);
    if abs(d_ny - d_fat) < 1e-9
        d_fat = d_ny; break
    end
    d_fat = d_ny;
end

if d_fat < d_fat_nom                                        % Ifall koncentrerade spänningen < max(spänning_nom) kommer dom ha samma diameter
    d_fat = d_fat_nom; end

Kt = halkalsfaktorer(d_fat/0.6, 0.6, rho1);                 % Faktorer vid slutlig diameter
K_tb_utm_b = Kt(2);  K_f_b = 1 + q*(K_tb_utm_b - 1);


D_fat = d_fat / 0.6;
sigma_fatigue_max = K_f_b*32/pi/(d_fat)^3*bendingTotal(i_1);

% Roterande Böjningsspänningsdiagram

sigma_rotation = [32/pi/(d_fat)^3*bendingTotal(1:i_1-1), sigma_fatigue_max...
                  32/pi/(D_fat)^3*bendingTotal(i_1:i_2), sigma_fatigue_max...
                  32/pi/(d_fat)^3*bendingTotal(i_2+1:i_3)];

sigma_rotation_nom = [32/pi/(d_fat_nom)^3*bendingTotal(1:i_1),...
                      32/pi/(D_fat_nom)^3*bendingTotal(i_1:i_2),...
                      32/pi/(d_fat_nom)^3*bendingTotal(i_2:i_3)];

nexttile; hold on; grid on;
plot(xPos, sigma_rotation_nom/1e6, 'g-')
plot(xPos, sigma_rotation/1e6, 'm--');
yline(sigma_fatigue_allowed/1e6, 'r--'); ylim([0, 1.15*sigma_fatigue_allowed/1e6]);
title('Roterande böjspänning');

xlabel('x [m]'); ylabel('\sigma_a [MPa]');
legend(sprintf('Nominell, D = %.2f mm', D_fat_nom*1000), sprintf('Med K_f, D = %.2f mm', D_fat*1000), 'Tillåten', 'Location', 'eastoutside');

if spara_figurer
    exportgraphics(fig_a, 'figur5a_B2_snittstorheter.pdf', 'ContentType', 'vector');
    exportgraphics(fig_b, 'figur5b_B2_spanningar.pdf', 'ContentType', 'vector');
end

fprintf("Stordiameter utmattning\n")
disp(D_fat*1000)
fprintf("Lilldiameter utmattning\n")
disp(D_fat*0.6*1000)
fprintf("Vid D_utm: K_tb = %.3f, K_f = %.3f\n", K_tb_utm_b, K_f_b)
