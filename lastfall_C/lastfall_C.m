%% Lastfall C - kurvtagning med konstant fart
run('konstanter.m');

marginal = 0.01;         % Relativ marginal till fartgränsen
bd = L/2;               % Drivningens läge från innerhjulet [m]
med_drevkraft = false;
rd = [];                % Drevets delningsradie [m]

D_guess = 0.050;         % Provdiameter mellan lagren [m]
diameterkvot = 0.6;      % d/D
visa_figurer = true;

assert(all([v_b R h b1 dh D_guess sigma_s sigma_u ns nu rho1] > 0) && ...
    b1 < bd && bd < L-b1 && marginal > 0 && marginal < 1 && q >= 0 && q <= 1, ...
    'Kontrollera fart, geometri, hållfasthetsvärden och fartmarginal.');
assert(~med_drevkraft || (isscalar(rd) && isfinite(rd) && rd > 0), ...
    'Ange positiv delningsradie rd om drevkraften ska ingå.');

%% Kurvfart och krafter på hjulen
r_h = dh/2;
hjulbas = df + db;
v_tipp = sqrt(g*R*L/(2*h));
gamma = (1-marginal)*min(1, v_tipp/v_b);
v_c = gamma*v_b;

F_c = m*v_c^2/R;
F_L = rho_luft*c*A*v_c^2/2;
F_D = F_L;
M_motor = F_D*r_h;
Fd = 0;
if med_drevkraft
    Fd = M_motor/rd;
end

N_B = (m*g*df + F_L*(h+h1))/hjulbas;
N_F = m*g - N_B;
V_i = m*g/2 - F_c*h/L;
V_y = m*g/2 + F_c*h/L;
assert(min([N_F N_B V_i V_y]) > 0, 'Valda indata ger förlorad hjulkontakt.');

% Index på hjulkrafterna: b = bak, f = fram, i = inner, y = ytter.
andel_i = V_i/(m*g);
andel_y = V_y/(m*g);
Vbi = N_B*andel_i;
Vby = N_B*andel_y;
Vfi = N_F*andel_i;
Vfy = N_F*andel_y;

H_B = F_c*df/hjulbas;
H_F = F_c - H_B;
Hbi = H_B*andel_i;
Hby = H_B*andel_y;
Hfi = H_F*andel_i;
Hfy = H_F*andel_y;

%% Lagerreaktioner
% x går från innerhjulet mot ytterhjulet, y framåt och z uppåt.
% Hbi och Hby verkar i -x vid marken och ger ett moment kring y.
b2 = L-b1;
lageravstand = b2-b1;

R_x1 = Hbi+Hby;          % Inre lagret tar hela axiallasten
R_x2 = 0;
R_y2 = -F_D/2 - Fd*(bd-b1)/lageravstand;
R_y1 = -(F_D + Fd + R_y2);
R_z2 = (b1*Vbi - b2*Vby + r_h*(Hbi+Hby))/lageravstand;
R_z1 = -(Vbi + Vby + R_z2);

%% Snittstorheter
% Dubbla ändpunkter ger vänster- och högergränsvärden vid lastpunkterna.
lastpunkter = [0 b1 bd b2 L];
n = 101;
del = [0 repelem(1:4,n) 5];
x = zeros(size(del));
x(end) = L;
for k = 1:4
    intervall = 2+(k-1)*n:1+k*n;
    x(intervall) = linspace(lastpunkter(k),lastpunkter(k+1),n);
end

hjul_i = del >= 1;
lager_i = del >= 2;
motor = del >= 3;
lager_y = del >= 4;
hjul_y = del >= 5;
havarm_1 = max(0,x-b1);
havarm_2 = max(0,x-b2);
havarm_d = max(0,x-bd);

N = Hbi*hjul_i - R_x1*lager_i + Hby*hjul_y;
Ty = F_D/2*(double(hjul_i)+double(hjul_y)) + R_y1*lager_i + Fd*motor + R_y2*lager_y;
Tz = Vbi*hjul_i + R_z1*lager_i + R_z2*lager_y + Vby*hjul_y;
My = Vbi*x + R_z1*havarm_1 + R_z2*havarm_2 + r_h*(Hbi*hjul_i + Hby*hjul_y);
Mz = F_D/2*x + R_y1*havarm_1 + Fd*havarm_d + R_y2*havarm_2;
torque = M_motor*(double(motor) - (double(hjul_i)+double(hjul_y))/2);
Mb = hypot(My,Mz);

kraftskala = max([1 N_B H_B F_D+Fd]);
assert(max(abs([N(end) Ty(end) Tz(end)])) < 1e-10*kraftskala && ...
    max(abs([My(end) Mz(end) torque(end)])) < 1e-10*L*kraftskala, ...
    'Axelns kraft- och momentjämvikt sluter inte.');

%% Spänningar vid provdiametern
i_axel = 2:numel(x)-1;
i_and = sort([2+(0:3)*n, 1+(1:4)*n]);   % Delsträckornas ändsnitt
i_kal = [1+n, 2+3*n];                   % Hålkälarnas smala sida

d_rel = diameterkvot*ones(size(x));
d_rel(del == 2 | del == 3) = 1;
d_lokal = D_guess*d_rel;
A_axel = pi*d_lokal.^2/4;
sigma_N = N./A_axel;
sigma_b = 32*Mb./(pi*d_lokal.^3);
tau_T = 16*torque./(pi*d_lokal.^3);
tau_V = 4*hypot(Ty,Tz)./(3*A_axel);    % Maximal tvärkraftsskjuvning i centrum
sigma_eff = hypot(abs(sigma_N)+sigma_b,sqrt(3)*tau_T);  % Vid ytan
[Mb_max,k] = max(Mb(i_and));
x_Mb_max = x(i_and(k));
[sigma_eff_max,k] = max(sigma_eff(i_and));
x_sigma_eff_max = x(i_and(k));
[~,k] = max(sigma_b(i_and));
x_sigma_b_max = x(i_and(k));

%% Dimensionering för C
% Effektivspänningen är konvex längs varje delsträcka, så max finns i ett ändsnitt.
% Spänningarna skalas med D^-2 för axiallast och D^-3 för böjning och vridning.
sigma_tillat = sigma_s/ns;
sigma_utm_tillat = sigma_u/nu;
a_N = abs(sigma_N(i_and))*D_guess^2;
a_b = sigma_b(i_and)*D_guess^3;
a_T = sqrt(3)*tau_T(i_and)*D_guess^3;

D_grans = @(aN,aB,aT) max(sqrt(max(aN)/sigma_tillat), ...
    (max(hypot(aB,aT))/sigma_tillat)^(1/3));
plastdiameter = @(aN,aB,aT) fzero(@(D) ...
    max(hypot(aN/D^2+aB/D^3,aT/D^3))-sigma_tillat, ...
    D_grans(aN,aB,aT)*[0.5 2]);
D_plast_nom = plastdiameter(a_N,a_b,a_T);
D_utm_nom = (max(a_b)/sigma_utm_tillat)^(1/3);
D_nom = max(D_plast_nom,D_utm_nom);

% Båda dimensioneringsvillkoren använder faktorer vid aktuell diameter.
Kt = @(D) halkalsfaktorer(D,diameterkvot,rho1);
skalning = @(D) D_guess/D;
sigma_kal = @(D) lokal_effektivspanning(Kt(D), ...
    sigma_N(i_kal)*skalning(D)^2, sigma_b(i_kal)*skalning(D)^3, ...
    tau_T(i_kal)*skalning(D)^3);
Kf = @(D) anvisningsfaktor(Kt(D),q);
sigma_a_kal = @(D) Kf(D)*sigma_b(i_kal)*skalning(D)^3;

% Gemensamt tabellintervall 0,02 <= rho1/d <= 0,25.
D_intervall = rho1./(diameterkvot*[0.25 0.02]);
D_plast = dimensionera_halkal(@(D) max(sigma_kal(D))/sigma_tillat-1, ...
    D_plast_nom,D_intervall);
D_utm = dimensionera_halkal(@(D) max(sigma_a_kal(D))/sigma_utm_tillat-1, ...
    D_utm_nom,D_intervall);
D_c = max(D_plast,D_utm);

Kt_c = Kt(D_c);
K_tb_utm_c = Kt_c(2);
K_f_c = Kf(D_c);
sigma_vm_kal_slut = sigma_kal(D_c);
sigma_a_kal_slut = sigma_a_kal(D_c);
sigma_vm_kal = [];
ns_kal_min = [];
if D_guess >= D_intervall(1) && D_guess <= D_intervall(2)
    sigma_vm_kal = sigma_kal(D_guess);
    ns_kal_min = sigma_s/max(sigma_vm_kal);
end
ns_kal_slut = sigma_s/max(sigma_vm_kal_slut);
nu_kal_slut = sigma_u/max(sigma_a_kal_slut);

% Var och av vilket villkor D_c bestäms. Hålkälen styr om dess krav är
% uppfyllt med likhet vid respektive diameter, annars styr ett nominellt snitt.
[~,k] = max(hypot(a_N/D_plast_nom^2 + a_b/D_plast_nom^3, a_T/D_plast_nom^3));
x_plast_nom = x(i_and(k));
[~,k] = max(a_b);
x_utm_nom = x(i_and(k));
if D_utm >= D_plast
    dim_villkor = 'utmattning (roterande böjning)';
    [kvot,k] = max(sigma_a_kal(D_utm)/sigma_utm_tillat);
    if kvot > 1 - 1e-6
        dim_plats = 'hålkäl med K_f';  x_dim = x(i_kal(k));
    else
        dim_plats = 'nominellt snitt'; x_dim = x_utm_nom;
    end
else
    dim_villkor = 'plasticering (effektivspänning)';
    [kvot,k] = max(sigma_kal(D_plast)/sigma_tillat);
    if kvot > 1 - 1e-6
        dim_plats = 'hålkäl med K_t';  x_dim = x(i_kal(k));
    else
        dim_plats = 'nominellt snitt'; x_dim = x_plast_nom;
    end
end

%% Resultat
fprintf('\nLASTFALL C\n');
fprintf('Kurvfart %.2f km/h, tippgräns %.2f km/h, gamma %.4f\n',v_c*3.6,v_tipp*3.6,gamma);
fprintf('Drivmoment %.2f Nm, drevkraft %.2f N\n',M_motor,Fd);
fprintf('Bakhjul inre/yttre: vertikalt %.1f / %.1f N, i sidled %.1f / %.1f N\n', ...
    Vbi,Vby,Hbi,Hby);
fprintf('Lagerkrafter [x, y, z] inre: [% .1f, % .1f, % .1f] N, yttre: [% .1f, % .1f, % .1f] N\n', ...
    R_x1,R_y1,R_z1,R_x2,R_y2,R_z2);
fprintf('Max böjmoment %.2f Nm vid x = %.3f m\n',Mb_max,x_Mb_max);
fprintf('Max nominell effektivspänning %.2f MPa vid x = %.3f m (D = %.1f mm)\n', ...
    sigma_eff_max/1e6,x_sigma_eff_max,D_guess*1e3);
fprintf('Nominellt diameterkrav: plasticering %.2f mm, utmattning %.2f mm\n', ...
    D_plast_nom*1e3,D_utm_nom*1e3);
fprintf('Diameterkrav med hålkälar: plasticering %.2f mm, utmattning %.2f mm\n', ...
    D_plast*1e3,D_utm*1e3);
fprintf('Dimensionerande diameter för C: D = %.2f mm, d = %.2f mm\n', ...
    D_c*1e3,diameterkvot*D_c*1e3);
fprintf('D_c bestäms av %s i %s vid x = %.3f m\n',dim_villkor,dim_plats,x_dim);
fprintf('Vid D_c: Kt axial %.3f, Kt böj %.3f, Kt vrid %.3f, Kf %.3f\n', ...
    Kt_c(1),Kt_c(2),Kt_c(3),K_f_c);
fprintf('Effektivspänning i inre/yttre hålkäl: %.2f / %.2f MPa (n_s = %.2f)\n', ...
    sigma_vm_kal_slut(1)/1e6,sigma_vm_kal_slut(2)/1e6,ns_kal_slut);
fprintf('Böjspänningsamplitud med Kf i inre/yttre hålkäl: %.2f / %.2f MPa (n_u = %.2f)\n', ...
    sigma_a_kal_slut(1)/1e6,sigma_a_kal_slut(2)/1e6,nu_kal_slut);

C = struct('x',x,'N',N,'Ty',Ty,'Tz',Tz,'My',My,'Mz',Mz,'T',torque, ...
    'Mb',Mb,'d_lokal',d_lokal,'sigma_N',sigma_N,'sigma_b',sigma_b, ...
    'sigma_plus',sigma_N+sigma_b,'sigma_minus',sigma_N-sigma_b, ...
    'tau_t',tau_T,'tau_T_max',tau_V,'sigma_vm',sigma_eff,'Mv',M_motor,'Fd',Fd, ...
    'gamma',gamma,'u',v_c,'v_tipp',v_tipp,'lagerkrafter',[R_x1 R_y1 R_z1; R_x2 R_y2 R_z2], ...
    'D_plast_nom',D_plast_nom,'D_utm_nom',D_utm_nom,'D_nom',D_nom, ...
    'D_plast',D_plast,'D_utm',D_utm,'D_c',D_c, ...
    'dim_villkor',dim_villkor,'dim_plats',dim_plats,'x_dim',x_dim, ...
    'lokal_plast_kontrollerad',true,'lokal_utm_kontrollerad',true, ...
    'x_Mb_max',x_Mb_max,'x_sigma_vm_max',x_sigma_eff_max,'x_sigma_b_max',x_sigma_b_max, ...
    'sigma_vm_kal',sigma_vm_kal,'ns_kal_min',ns_kal_min, ...
    'Kt_c',Kt_c,'K_tb_utm_c',K_tb_utm_c,'K_f_c',K_f_c, ...
    'x_kal',x(i_kal),'sigma_vm_kal_slut',sigma_vm_kal_slut, ...
    'sigma_a_kal_slut',sigma_a_kal_slut,'ns_kal_slut',ns_kal_slut,'nu_kal_slut',nu_kal_slut);

%% Diagram - samma upplägg som lastfall b
if visa_figurer
    figure('Name', 'Lastfall C');
    tiledlayout(3, 2);                                              % Skapar en plotmatris med form 3x2

    % Tvär- och normalkrafter
    nexttile; hold on;
    plot(x, Ty, "b"); plot(x, Tz, "r"); plot(x, hypot(Ty,Tz), "g--"); plot(x, N, "k");
    title("Tvär- och normalkrafter"); ylabel('Kraft [N]'); xlabel('x [m]'); grid on;
    legend("V_{y}", "V_{z}", 'V_{res}', 'N');

    % Böjmoment
    nexttile; hold on;
    plot(x, My, "b"); plot(x, Mz, "r"); plot(x, Mb, "g--");
    title("Böjmoment"); ylabel("Böjmoment [Nm]"); xlabel("x [m]");
    legend("M_{y}", "M_{z}", 'M_{b}'); grid on;

    % Vridmoment
    nexttile; plot(x, torque, 'b'); grid on; title('Vridmoment');
    xlabel('x [m]'); ylabel('T_x [Nm]');

    % Nominella spänningar vid antagen diameter
    xs = x(i_axel);                                                 % Utan de nollställda ändpunkterna
    nexttile; hold on;
    plot(xs, abs(sigma_b(i_axel)), 'b'); plot(xs, abs(tau_T(i_axel)), 'r');
    plot(xs, abs(tau_V(i_axel)), 'g'); plot(xs, abs(sigma_N(i_axel)), 'k');
    title(sprintf('Nominella spänningar, Antagen diameter: %.0f mm', D_guess*1000)); grid on;
    xlabel('x [m]'); ylabel('Spänning [Pa]');
    legend('Böjspänning','Vridskjuvspänning','Böjskjuvspänning','Normalspänning');
    % OBS! Böj-, vrid- och normalspänning är för axelns ytteryta och böjskjuvspänning för axelns centrum

    % Effektivspänning - nominell vid D_plast_nom och med K_t i hålkälarna vid D_plast
    eff = @(D) hypot(abs(sigma_N)*skalning(D)^2 + sigma_b*skalning(D)^3, ...
        sqrt(3)*tau_T*skalning(D)^3);
    sigma_eff_nom = eff(D_plast_nom);
    sigma_eff_D = eff(D_plast);
    sigma_eff_D(i_kal) = sigma_kal(D_plast);                        % Vid lagren är spänningskoncentrationen

    nexttile; hold on; grid on;
    plot(xs, sigma_eff_nom(i_axel), 'g-');
    plot(xs, sigma_eff_D(i_axel), 'm--');
    yline(sigma_tillat, 'r--'); ylim([0 sigma_tillat*1.15]);
    title(sprintf('Nominell Effektivspänning D_{nom} = %.2f mm vs Effektivspänning D_{eff} = %.2f mm', ...
        D_plast_nom*1000, D_plast*1000))
    xlabel('x [m]'); ylabel('\sigma_{eff} [Pa]');
    legend('\sigma_{eff,nom}', '\sigma_{eff}', '\sigma_{tillåten}');

    % Roterande böjspänning - nominell vid D_utm_nom och med K_f i hålkälarna vid D_utm
    sigma_rotation_nom = sigma_b*skalning(D_utm_nom)^3;
    sigma_rotation = sigma_b*skalning(D_utm)^3;
    sigma_rotation(i_kal) = sigma_a_kal(D_utm);                     % Vid lagren är anvisningseffekten

    nexttile; hold on; grid on;
    plot(xs, sigma_rotation_nom(i_axel), 'g-');
    plot(xs, sigma_rotation(i_axel), 'm--');
    yline(sigma_utm_tillat, 'r--'); ylim([0, 1.15*sigma_utm_tillat]);
    title(sprintf('Nominell Roterande böjspänning, D_{utm,nom} = %.2f mm vs Roterande böjspänning, D_{utm} = %.2f mm', ...
        D_utm_nom*1000, D_utm*1000));
    xlabel('x [m]'); ylabel('\sigma_a [Pa]');
    legend('\sigma_a_{,nom}', '\sigma_a', '\sigma_{tillåten}');
end

function Kt = halkalsfaktorer(D,diameterkvot,rho1)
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

function sigma_eff = lokal_effektivspanning(Kt,sigma_N,sigma_b,tau_T)
    sigma_eff = hypot(Kt(1)*abs(sigma_N)+Kt(2)*sigma_b,sqrt(3)*Kt(3)*tau_T);
end

function Kf = anvisningsfaktor(Kt,q)
    Kf = 1 + q*(Kt(2)-1);
end

function D = dimensionera_halkal(rest,D_nom,D_intervall)
    D_min = max(D_nom,D_intervall(1));
    D_max = D_intervall(2);
    assert(D_min <= D_max && rest(D_max) <= 0, ...
        'Diameterkravet ligger utanför Kt-tabellernas intervall för rho1/d.');
    if rest(D_min) <= 0
        D = D_min;
    else
        D = fzero(rest,[D_min D_max]);
    end
end
