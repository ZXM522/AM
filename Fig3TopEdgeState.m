figure;

%%================================================================%
subplot(2,4,2)
% 参数设置
t1 = -2.5; t2 = 1.5; t = 1; lambda = 1.2; J = 1.0; gamma = 2.0;
Nk = 1000; % 布里渊区离散点数
kx = linspace(-pi, pi, Nk);
ky = linspace(-pi, pi, Nk);
[KX, KY] = meshgrid(kx, ky);

% 预置能带存储矩阵
E_real_up = zeros(Nk, Nk, 2); % 自旋向上实部 (2能带)
E_imag_up = zeros(Nk, Nk, 2); % 自旋向上虚部
E_real_dn = zeros(Nk, Nk, 2); % 自旋向下实部
E_imag_dn = zeros(Nk, Nk, 2); % 自旋向下虚部

% 计算所有k点的能谱
for i = 1:Nk
    for j = 1:Nk
        kx_val = KX(i,j); 
        ky_val = KY(i,j);
        
        % 计算公共系数
        h0 = -(t1 + t2)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(t1 - t2)*(cos(kx_val) - cos(ky_val));
        
        % ===== 自旋向上哈密顿量 =====
        hz_up = h3 + J + 1i*gamma;
        H_up = [h0 + hz_up,   h1 - 1i*h2; 
                h1 + 1i*h2, h0 - hz_up];
        
        % 计算本征值
        E_up = eig(H_up);
        [~, idx] = sort(real(E_up)); % 按实部排序
        E_up = E_up(idx);
        
        % 存储结果
        E_real_up(i, j, :) = real(E_up);
        E_imag_up(i, j, :) = imag(E_up);
        
        % ===== 自旋向下哈密顿量 =====
        hz_dn = h3 - J - 1i*gamma;
        H_dn = [h0 + hz_dn,   h1 + 1i*h2;  % 注意h2项符号变化
                h1 - 1i*h2, h0 - hz_dn];  % 注意h2项符号变化
        
        % 计算本征值
        E_dn = eig(H_dn);
        [~, idx] = sort(real(E_dn)); % 按实部排序
        E_dn = E_dn(idx);
        
        % 存储结果
        E_real_dn(i, j, :) = real(E_dn);
        E_imag_dn(i, j, :) = imag(E_dn);
    end
end

% 绘制四个能带
dd = 0.2;
sf1=surf(KX, KY, E_real_up(:,:,1), 'FaceColor', 'r', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
surf(KX, KY, E_real_up(:,:,2), 'FaceColor', 'r', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
sf2=surf(KX, KY, E_real_dn(:,:,1), 'FaceColor', 'b', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
surf(KX, KY, E_real_dn(:,:,2), 'FaceColor', 'b', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
xlabel('k_x'); ylabel('k_y'); zlabel('Re(E)');
legend([sf1,sf2],{'Spin-↑', 'Spin-↓'}, 'Location', 'best');
view(-45, 30);
grid on;
hold off;


%% =================================================================%
subplot(2,4,6)
% 参数设置
t1 = -2.5; t2 = 1.5; t = 1; lambda = 1.2; J = 1.0; gamma = 4.0;
Nk = 1000; % 布里渊区离散点数
kx = linspace(-pi, pi, Nk);
ky = linspace(-pi, pi, Nk);
[KX, KY] = meshgrid(kx, ky);

% 预置能带存储矩阵
E_real_up = zeros(Nk, Nk, 2); % 自旋向上实部 (2能带)
E_imag_up = zeros(Nk, Nk, 2); % 自旋向上虚部
E_real_dn = zeros(Nk, Nk, 2); % 自旋向下实部
E_imag_dn = zeros(Nk, Nk, 2); % 自旋向下虚部

% 计算所有k点的能谱
for i = 1:Nk
    for j = 1:Nk
        kx_val = KX(i,j); 
        ky_val = KY(i,j);
        
        % 计算公共系数
        h0 = -(t1 + t2)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(t1 - t2)*(cos(kx_val) - cos(ky_val));
        
        % ===== 自旋向上哈密顿量 =====
        hz_up = h3 + J + 1i*gamma;
        H_up = [h0 + hz_up,   h1 - 1i*h2; 
                h1 + 1i*h2, h0 - hz_up];
        
        % 计算本征值
        E_up = eig(H_up);
        [~, idx] = sort(real(E_up)); % 按实部排序
        E_up = E_up(idx);
        
        % 存储结果
        E_real_up(i, j, :) = real(E_up);
        E_imag_up(i, j, :) = imag(E_up);
        
        % ===== 自旋向下哈密顿量 =====
        hz_dn = h3 - J - 1i*gamma;
        H_dn = [h0 + hz_dn,   h1 + 1i*h2;  % 注意h2项符号变化
                h1 - 1i*h2, h0 - hz_dn];  % 注意h2项符号变化
        
        % 计算本征值
        E_dn = eig(H_dn);
        [~, idx] = sort(real(E_dn)); % 按实部排序
        E_dn = E_dn(idx);
        
        % 存储结果
        E_real_dn(i, j, :) = real(E_dn);
        E_imag_dn(i, j, :) = imag(E_dn);
    end
end

%%计算上自旋简并点
lambda0 =4*lambda;
td = (t1 - t2)/2;
a = 16*t^2 + lambda0^2; % 二次项系数恒定
J1 = J/td;

% 计算B系数（与J相关）
b = -(4*t^2*J1 + 2*lambda0^2 + (lambda0^2*J1)/4);
c_base = lambda0^2*(1+J1/4); % c = c_base - gamma^2
c = c_base - gamma^2;

% 初始化存储
up_EPs = [];
dn_EPs = [];

% 计算判别式
discriminant = b^2 - 4*a*c;

if discriminant >= 0
    % 求根
    x1 = (-b - sqrt(discriminant))/(2*a);
    x2 = (-b + sqrt(discriminant))/(2*a);
    
    % 检查零点存在性
    xmin = max(0, J1/4);
    xmax = min(1, 1+J1/4);
    mky1 = abs(2*x1-1-J1/2);
    mky2 = abs(2*x2-1-J1/2);
    
    % 处理x1
    if (x1 >= xmin && x1 <= xmax) && (mky1 <= 1)
        % 反解kx
        kx11 = 2*acos(sqrt(x1));
        kx12 = -2*acos(sqrt(x1));
        
        % 反解ky
        cos_kx = cos(kx11);
        cos_ky = cos_kx - J1/2;
        ky11 = acos(cos_ky);
        ky12 = -acos(cos_ky);
        
        up_EPs = [up_EPs; kx11, ky11; kx11, ky12; kx12, ky11; kx12, ky12];
    end
    
    % 处理x2
    if (x2 >= xmin && x2 <= xmax) && (mky2 <= 1)
        % 反解kx
        kx21 = 2*acos(sqrt(x2));
        kx22 = -2*acos(sqrt(x2));
        
        % 反解ky
        cos_kx = cos(kx21);
        cos_ky = cos_kx - J1/2;
        ky21 = acos(cos_ky);
        ky22 = -acos(cos_ky);
        
        up_EPs = [up_EPs; kx21, ky21; kx21, ky22; kx22, ky21; kx22, ky22];
    end
end

%计算下自旋简并点（类比上自旋）
% 主要变化：J1_dn = -J/td（因为自旋向下时J变为-J）
J1_dn = -J/td;

% 计算系数（公式与上自旋相同）
b_dn = -(4*t^2*J1_dn + 2*lambda0^2 + (lambda0^2*J1_dn)/4);
c_base_dn = lambda0^2*(1+J1_dn/4);
c_dn = c_base_dn - gamma^2;

% 计算判别式
discriminant_dn = b_dn^2 - 4*a*c_dn;

if discriminant_dn >= 0
    % 求根
    x1_dn = (-b_dn - sqrt(discriminant_dn))/(2*a);
    x2_dn = (-b_dn + sqrt(discriminant_dn))/(2*a);
    
    % 检查零点存在性
    xmin_dn = max(0, J1_dn/4);
    xmax_dn = min(1, 1+J1_dn/4);
    mky1_dn = abs(2*x1_dn-1-J1_dn/2);
    mky2_dn = abs(2*x2_dn-1-J1_dn/2);
    
    % 处理x1_dn
    if (x1_dn >= xmin_dn && x1_dn <= xmax_dn) && (mky1_dn <= 1)
        % 反解kx
        kx11_dn = 2*acos(sqrt(x1_dn));
        kx12_dn = -2*acos(sqrt(x1_dn));
        
        % 反解ky
        cos_kx = cos(kx11_dn);
        cos_ky = cos_kx - J1_dn/2;
        ky11_dn = acos(cos_ky);
        ky12_dn = -acos(cos_ky);
        
        dn_EPs = [dn_EPs; kx11_dn, ky11_dn; kx11_dn, ky12_dn; kx12_dn, ky11_dn; kx12_dn, ky12_dn];
    end
    
    % 处理x2_dn
    if (x2_dn >= xmin_dn && x2_dn <= xmax_dn) && (mky2_dn <= 1)
        % 反解kx
        kx21_dn = 2*acos(sqrt(x2_dn));
        kx22_dn = -2*acos(sqrt(x2_dn));
        
        % 反解ky
        cos_kx = cos(kx21_dn);
        cos_ky = cos_kx - J1_dn/2;
        ky21_dn = acos(cos_ky);
        ky22_dn = -acos(cos_ky);
        
        dn_EPs = [dn_EPs; kx21_dn, ky21_dn; kx21_dn, ky22_dn; kx22_dn, ky21_dn; kx22_dn, ky22_dn];
    end
end

%绘制所有能带实部在同一图中，并标注简并点
dd = 0.2;
% 绘制四个能带
sf3=surf(KX, KY, E_real_up(:,:,1), 'FaceColor', 'r', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
surf(KX, KY, E_real_up(:,:,2), 'FaceColor', 'r', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
sf4=surf(KX, KY, E_real_dn(:,:,1), 'FaceColor', 'b', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;
surf(KX, KY, E_real_dn(:,:,2), 'FaceColor', 'b', 'FaceAlpha', dd, 'EdgeColor', 'none');hold on;

szx=0.0;szz=2.0;
% 标注上自旋简并点（红色）
if ~isempty(up_EPs)
    % 计算简并点处的能量值（取第一个能带）
    z_up = zeros(size(up_EPs, 1), 1);
    for i = 1:size(up_EPs, 1)
        kx_val = up_EPs(i, 1);
        ky_val = up_EPs(i, 2);
        
        % 计算系数
        h0 = -(t1 + t2)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(t1 - t2)*(cos(kx_val) - cos(ky_val));
        hz_up = h3 + J + 1i*gamma;
        H_up = [h0 + hz_up,   h1 - 1i*h2;
            h1 + 1i*h2, h0 - hz_up];
        E_up = eig(H_up);
        z_up(i) = min(real(E_up)); % 取最小能量值
    end
    Ep1=scatter3(up_EPs(:,1), up_EPs(:,2), z_up, 50, 'r', 'filled', 'MarkerEdgeColor', 'k');
    text(up_EPs(1, 1)-szx, up_EPs(1, 2)-szx, z_up(1)+szz, '$EP^{\uparrow}_{1}$','Interpreter','latex','FontSize', 8,'Color', 'red');  hold on;     
    text(up_EPs(2, 1)-szx, up_EPs(2, 2)-szx, z_up(2)+szz, '$EP^{\uparrow}_{2}$','Interpreter','latex','FontSize', 8,'Color', 'red');hold on;
    text(up_EPs(3, 1)-szx, up_EPs(3, 2)-szx, z_up(3)+szz, '$EP^{\uparrow}_{3}$','Interpreter','latex','FontSize', 8,'Color', 'red'); hold on;
    text(up_EPs(4, 1)-szx, up_EPs(4, 2)-szx, z_up(4)+szz, '$EP^{\uparrow}_{4}$','Interpreter','latex','FontSize', 8,'Color', 'red'); hold on;
end

% 标注下自旋简并点（蓝色）
if ~isempty(dn_EPs)
    % 计算简并点处的能量值（取第一个能带）
    z_dn = zeros(size(dn_EPs, 1), 1);
    for i = 1:size(dn_EPs, 1)
        kx_val = dn_EPs(i, 1);
        ky_val = dn_EPs(i, 2);
        
        % 计算系数
        h0 = -(t1 + t2)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(t1 - t2)*(cos(kx_val) - cos(ky_val));
        hz_dn = h3 - J - 1i*gamma;
        H_dn = [h0 + hz_dn,   h1 + 1i*h2;
                h1 - 1i*h2, h0 - hz_dn];
        E_dn = eig(H_dn);
        z_dn(i) = min(real(E_dn)); % 取最小能量值
    end
    Ep2=scatter3(dn_EPs(:,1), dn_EPs(:,2), z_dn, 50, 'b', 'filled', 'MarkerEdgeColor', 'k');
    text(dn_EPs(1, 1)-szx, dn_EPs(1, 2)-szx, z_dn(1)+szz, '$EP^{\downarrow}_{1}$','Interpreter','latex','FontSize', 8,'Color', 'blue');   hold on;    
    text(dn_EPs(2, 1)-szx, dn_EPs(2, 2)-szx, z_dn(2)+szz, '$EP^{\downarrow}_{2}$','Interpreter','latex','FontSize', 8,'Color', 'blue');hold on;
    text(dn_EPs(3, 1)-szx, dn_EPs(3, 2)-szx, z_dn(3)+szz, '$EP^{\downarrow}_{3}$','Interpreter','latex','FontSize', 8,'Color', 'blue'); hold on;
    text(dn_EPs(4, 1)-szx, dn_EPs(4, 2)-szx, z_dn(4)+szz, '$EP^{\downarrow}_{4}$','Interpreter','latex','FontSize', 8,'Color', 'blue'); hold on;

end

xlabel('k_x'); ylabel('k_y'); zlabel('Re(E)');
legend([sf3,sf4,Ep1,Ep2],{'Spin-↑', 'Spin-↓', '↑ EPs', '↓ EPs'}, 'Location', 'best');
% legend([sf1,sf2],{'Spin-↑', 'Spin-↓'}, 'Location', 'best');
view(-45, 30);
grid on;
hold off;

%%
%%=============================================================
subplot(2,4,3)
% 参数设置
t1 = -1.0; % 跳跃参数 t1
ta =-2.5; % 跳跃参数 ta
tb =+1.5; % 跳跃参数 tb
J = 1;  % 耦合常数 JN<4td=8是拓扑区，td=(ta-tb)/2=-2,t2=(ta+tb)/2=-0.5.
lambda =1.2; % 自旋轨道耦合强度 lambda,注意是文献中的1/4, HSO(k) = λ/4 sin kx2sinky2τyσz,在新版本手稿中已经统一为4λsin kx2sinky2τyσz
Nx = 100; % x 方向的动量点数
Ny = 50; % y 方向的格点数,元胞数
gama=2; %非厄米
SS=10;

% y 方向的动量网格
kx= linspace(-1*pi, 1*pi, Nx); % x 方向的动量范围 [-π, π]
% kx= linspace(-0.2945, -0.294, Nx); % x 方向的动量范围 [-π, π]
% 初始化能谱存储
eigenvalues = zeros(4*Ny, Nx); % 每个 kx 对应 4*Ny 个特征值

% 构建哈密顿量并计算能谱
for n = 1:Nx
    H_k=zeros(4*Nx, 4*Nx); % 初始化哈密顿量,每个 ky 对应 4*Nx 维的哈密顿量矩阵
    % y 方向的动量
    kx_val = kx(n);

      % 元胞内矩阵，上自旋
    H11_up=[J+2*(-ta)*cos(kx_val)+1i*gama,((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(1i*kx_val);
           ((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(-1i*kx_val),-J+2*(-tb)*cos(kx_val)-1i*gama];
    H12_up=[(-tb),0;((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(-1i*kx_val),(-ta)]; H21_up=H12_up';
    % 元胞内矩阵，下自旋
    H11_dn=[-J+2*(-ta)*cos(kx_val)-1i*gama,((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(1i*kx_val);
           ((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(-1i*kx_val),J+2*(-tb)*cos(kx_val)+1i*gama];
    H12_dn=[(-tb),0;((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(-1i*kx_val),(-ta)]; H21_dn=H12_dn';

    % 构建哈密顿量,基矢空间先2*Ny维的上自旋，后2*Ny的下自旋；
    Hup_k=kron(eye(Ny),H11_up)+ kron(diag(ones(Ny-1, 1), 1),H12_up) + kron(diag(ones(Ny-1, 1), -1),H21_up);
    Hdn_k=kron(eye(Ny),H11_dn)+ kron(diag(ones(Ny-1, 1), 1),H12_dn) + kron(diag(ones(Ny-1, 1), -1),H21_dn);
    H_k=kron([1,0;0,0],Hup_k)+kron([0,0;0,1],Hdn_k);

    % 对角化哈密顿量
    [eig_Wave_up,eig_vals_up] =eig(Hup_k);     eigenvalues_up(:, n)=diag(eig_vals_up);  EigWaveUp(n,:,:)=eig_Wave_up;
    [eig_Wave_dn,eig_vals_dn] =eig(Hdn_k);     eigenvalues_dn(:, n)=diag(eig_vals_dn); EigWaveDn(n,:,:)=eig_Wave_dn;
    [eig_Wave,eig_vals] = eig(H_k);            eigenvalues(:, n) = diag(eig_vals); % 存储特征值
    for countNval=1:2*Ny
        IPR_up(countNval,n)=sum(abs(eig_Wave_up(:,countNval)).^4);
        IPR_dn(countNval,n)=sum(abs(eig_Wave_dn(:,countNval)).^4);
    end

end

hold on;
for band = 1:2*Ny
    scatter(real(eigenvalues_up(band, :)), imag(eigenvalues_up(band, :)),SS,IPR_up(band,:),'filled'); % 绘制每条能带
    scatter(real(eigenvalues_dn(band, :)), imag(eigenvalues_dn(band, :)),SS,IPR_dn(band,:),'filled'); % 绘制每条能带
end
scatter(0,[1.51717,0.863,-0.895,-1.51],14,'black','filled'); 
text(-0.25,1.4,'E');
text(-0.25,0.795,'F');
text(-0.25,-0.73,'G');
text(-0.25,-1.417,'H');
xlabel('Re(E)');
ylabel('Im(E)');
colorbar;
grid on;
hold off;
hold on;



h1=subplot(8,4,4);
% 找出实部为零的位置索引
[rowUp, colUp] = find(abs(real(eigenvalues_up))< 0.1);  % 使用小量容差避免浮点误差
Nzero=length(rowUp);
for ct=1:Nzero
    if abs(imag(eigenvalues_up(rowUp(ct), colUp(ct))))>1
        eigenvalues_up(rowUp(ct), colUp(ct))
        plot(1:2*Ny,abs(EigWaveUp(colUp(ct),:,rowUp(ct))).^2,'r.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
legend('Spin-↑,Point E');
set(gca,'xticklabel',[],'YLim',[-0.01,0.8])
set(gca,'YAxisLocation','left')

h2=subplot(8,4,8);
[row, col] = find(abs(real(eigenvalues_dn))< 0.2);  % 使用小量容差避免浮点误差
Nzero=length(row);
for ct=1:Nzero
    if abs(imag(eigenvalues_dn(row(ct), col(ct))))<1
        plot(1:2*Ny,abs(EigWaveDn(col(ct),:,row(ct))).^2,'b.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
legend('Spin-↓,Point F');
set(gca,'xticklabel',[],'YLim',[-0.01,0.5])
set(gca,'YAxisLocation','left')



h3=subplot(8,4,12);
[rowUp, colUp] = find(abs(real(eigenvalues_up))< 0.1);  % 使用小量容差避免浮点误差
Nzero=length(rowUp);
for ct=1:Nzero
    if abs(imag(eigenvalues_up(rowUp(ct), colUp(ct))))<1
        eigenvalues_up(rowUp(ct), colUp(ct))
        plot(1:2*Ny,abs(EigWaveUp(colUp(ct),:,rowUp(ct))).^2,'r.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
legend('Spin-↑,Point G');
set(gca,'xticklabel',[],'YLim',[-0.01,0.5])
set(gca,'YAxisLocation','left')

h4=subplot(8,4,16);
[row, col] = find(abs(real(eigenvalues_dn))< 0.2);  % 使用小量容差避免浮点误差
Nzero=length(row);
for ct=1:Nzero
    if abs(imag(eigenvalues_dn(row(ct), col(ct))))>1
        plot(1:2*Ny,abs(EigWaveDn(col(ct),:,row(ct))).^2,'b.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
legend('Spin-↓,Point H');
axis([1 2*Ny -0.01 0.8]);
set(gca,'YAxisLocation','left')

set(h1,'Position',[0.75 0.85-0.005 0.2 0.1])
set(h2,'Position',[0.75 0.75-0.005 0.2 0.1])
set(h3,'Position',[0.75 0.65-0.005 0.2 0.1])
set(h4,'Position',[0.75 0.55 0.2 0.1])
xlabel('site');
ylabel('|\psi(y)|^{2}');
hold off;
%%



%% ==============================================
clear;
subplot(2,4,7)
% 参数设置
t1 = -1.0; % 跳跃参数 t1
ta =-2.5; % 跳跃参数 ta
tb =+1.5; % 跳跃参数 tb
J = 1;  % 耦合常数 JN<4td=8是拓扑区，td=(ta-tb)/2=-2,t2=(ta+tb)/2=-0.5.
lambda =1.2; % 自旋轨道耦合强度 lambda,注意是文献中的1/4, HSO(k) = λ/4 sin kx2sinky2τyσz,在新版本手稿中已经统一为4λsin kx2sinky2τyσz
Nx = 100; % x 方向的动量点数
Ny = 50; % y 方向的格点数,元胞数
gama=4; %非厄米
SS=10;

% y 方向的动量网格
kx= linspace(-1*pi, 1*pi, Nx); % x 方向的动量范围 [-π, π]
% kx= linspace(-0.2945, -0.294, Nx); % x 方向的动量范围 [-π, π]
% 初始化能谱存储
eigenvalues = zeros(4*Ny, Nx); % 每个 kx 对应 4*Ny 个特征值

% 构建哈密顿量并计算能谱
for n = 1:Nx
    H_k=zeros(4*Nx, 4*Nx); % 初始化哈密顿量,每个 ky 对应 4*Nx 维的哈密顿量矩阵
    % y 方向的动量
    kx_val = kx(n);

    % 元胞内矩阵，上自旋
    H11_up=[J+2*(-ta)*cos(kx_val)+1i*gama,((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(1i*kx_val);
           ((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(-1i*kx_val),-J+2*(-tb)*cos(kx_val)-1i*gama];
    H12_up=[(-tb),0;((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(-1i*kx_val),(-ta)]; H21_up=H12_up';
    % 元胞内矩阵，下自旋
    H11_dn=[-J+2*(-ta)*cos(kx_val)-1i*gama,((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(1i*kx_val);
           ((-t1)-1i*lambda)+((-t1)+1i*lambda)*exp(-1i*kx_val),J+2*(-tb)*cos(kx_val)+1i*gama];
    H12_dn=[(-tb),0;((-t1)+1i*lambda)+((-t1)-1i*lambda)*exp(-1i*kx_val),(-ta)]; H21_dn=H12_dn';

    % 构建哈密顿量,基矢空间先2*Ny维的上自旋，后2*Ny的下自旋；
    Hup_k=kron(eye(Ny),H11_up)+ kron(diag(ones(Ny-1, 1), 1),H12_up) + kron(diag(ones(Ny-1, 1), -1),H21_up);
    Hdn_k=kron(eye(Ny),H11_dn)+ kron(diag(ones(Ny-1, 1), 1),H12_dn) + kron(diag(ones(Ny-1, 1), -1),H21_dn);
    H_k=kron([1,0;0,0],Hup_k)+kron([0,0;0,1],Hdn_k);

    % 对角化哈密顿量
    [eig_Wave_up,eig_vals_up] =eig(Hup_k);     eigenvalues_up(:, n)=diag(eig_vals_up);  EigWaveUp(n,:,:)=eig_Wave_up;
    [eig_Wave_dn,eig_vals_dn] =eig(Hdn_k);     eigenvalues_dn(:, n)=diag(eig_vals_dn); EigWaveDn(n,:,:)=eig_Wave_dn;
    [eig_Wave,eig_vals] = eig(H_k);            eigenvalues(:, n) = diag(eig_vals); % 存储特征值
    for countNval=1:2*Ny
        IPR_up(countNval,n)=sum(abs(eig_Wave_up(:,countNval)).^4);
        IPR_dn(countNval,n)=sum(abs(eig_Wave_dn(:,countNval)).^4);
    end
end



%%计算上自旋简并点
lambda0 =4*lambda;
td = (ta - tb)/2;
a = 16*t1^2 + lambda0^2; % 二次项系数恒定
J1 = J/td;

% 计算B系数（与J相关）
b = -(4*t1^2*J1 + 2*lambda0^2 + (lambda0^2*J1)/4);
c_base = lambda0^2*(1+J1/4); % c = c_base - gamma^2
c = c_base - gama^2;

% 初始化存储
up_EPs = [];
dn_EPs = [];

% 计算判别式
discriminant = b^2 - 4*a*c;

if discriminant >= 0
    % 求根
    x1 = (-b - sqrt(discriminant))/(2*a);
    x2 = (-b + sqrt(discriminant))/(2*a);
    
    % 检查零点存在性
    xmin = max(0, J1/4);
    xmax = min(1, 1+J1/4);
    mky1 = abs(2*x1-1-J1/2);
    mky2 = abs(2*x2-1-J1/2);
    
    % 处理x1
    if (x1 >= xmin && x1 <= xmax) && (mky1 <= 1)
        % 反解kx
        kx11 = 2*acos(sqrt(x1));
        kx12 = -2*acos(sqrt(x1));
        
        % 反解ky
        cos_kx = cos(kx11);
        cos_ky = cos_kx - J1/2;
        ky11 = acos(cos_ky);
        ky12 = -acos(cos_ky);
        
        up_EPs = [up_EPs; kx11, ky11; kx11, ky12; kx12, ky11; kx12, ky12];
    end
    
    % 处理x2
    if (x2 >= xmin && x2 <= xmax) && (mky2 <= 1)
        % 反解kx
        kx21 = 2*acos(sqrt(x2));
        kx22 = -2*acos(sqrt(x2));
        
        % 反解ky
        cos_kx = cos(kx21);
        cos_ky = cos_kx - J1/2;
        ky21 = acos(cos_ky);
        ky22 = -acos(cos_ky);
        
        up_EPs = [up_EPs; kx21, ky21; kx21, ky22; kx22, ky21; kx22, ky22];
    end
end

%计算下自旋简并点（类比上自旋）
% 主要变化：J1_dn = -J/td（因为自旋向下时J变为-J）
J1_dn = -J/td;

% 计算系数（公式与上自旋相同）
b_dn = -(4*t1^2*J1_dn + 2*lambda0^2 + (lambda0^2*J1_dn)/4);
c_base_dn = lambda0^2*(1+J1_dn/4);
c_dn = c_base_dn - gama^2;

% 计算判别式
discriminant_dn = b_dn^2 - 4*a*c_dn;

if discriminant_dn >= 0
    % 求根
    x1_dn = (-b_dn - sqrt(discriminant_dn))/(2*a);
    x2_dn = (-b_dn + sqrt(discriminant_dn))/(2*a);
    
    % 检查零点存在性
    xmin_dn = max(0, J1_dn/4);
    xmax_dn = min(1, 1+J1_dn/4);
    mky1_dn = abs(2*x1_dn-1-J1_dn/2);
    mky2_dn = abs(2*x2_dn-1-J1_dn/2);
    
    % 处理x1_dn
    if (x1_dn >= xmin_dn && x1_dn <= xmax_dn) && (mky1_dn <= 1)
        % 反解kx
        kx11_dn = 2*acos(sqrt(x1_dn));
        kx12_dn = -2*acos(sqrt(x1_dn));
        
        % 反解ky
        cos_kx = cos(kx11_dn);
        cos_ky = cos_kx - J1_dn/2;
        ky11_dn = acos(cos_ky);
        ky12_dn = -acos(cos_ky);
        
        dn_EPs = [dn_EPs; kx11_dn, ky11_dn; kx11_dn, ky12_dn; kx12_dn, ky11_dn; kx12_dn, ky12_dn];
    end
    
    % 处理x2_dn
    if (x2_dn >= xmin_dn && x2_dn <= xmax_dn) && (mky2_dn <= 1)
        % 反解kx
        kx21_dn = 2*acos(sqrt(x2_dn));
        kx22_dn = -2*acos(sqrt(x2_dn));
        
        % 反解ky
        cos_kx = cos(kx21_dn);
        cos_ky = cos_kx - J1_dn/2;
        ky21_dn = acos(cos_ky);
        ky22_dn = -acos(cos_ky);
        
        dn_EPs = [dn_EPs; kx21_dn, ky21_dn; kx21_dn, ky22_dn; kx22_dn, ky21_dn; kx22_dn, ky22_dn];
    end
end
% 标注上自旋简并点（红色）
if ~isempty(up_EPs)
    % 计算简并点处的能量值（取第一个能带）
    z_up = zeros(size(up_EPs, 1), 1);
    for i = 1:size(up_EPs, 1)
        kx_val = up_EPs(i, 1);
        ky_val = up_EPs(i, 2);
        
        % 计算系数
        h0 = -(ta + tb)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t1 * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(ta - tb)*(cos(kx_val) - cos(ky_val));
        hz_up = h3 + J + 1i*gama;
        H_up = [h0 + hz_up,   h1 - 1i*h2; 
                h1 + 1i*h2, h0 - hz_up];
        E_up = eig(H_up);
        z_up(i) = min(real(E_up)); % 取最小能量值
    end
end

% 标注下自旋简并点（蓝色）
if ~isempty(dn_EPs)
    % 计算简并点处的能量值（取第一个能带）
    z_dn = zeros(size(dn_EPs, 1), 1);
    for i = 1:size(dn_EPs, 1)
        kx_val = dn_EPs(i, 1);
        ky_val = dn_EPs(i, 2);
        
        % 计算系数
        h0 = -(ta + tb)*(cos(kx_val) + cos(ky_val));
        h1 = -4*t1 * cos(kx_val/2) * cos(ky_val/2);
        h2 = 4*lambda * sin(kx_val/2) * sin(ky_val/2);
        h3 = -(ta - tb)*(cos(kx_val) - cos(ky_val));
        hz_dn = h3 - J - 1i*gama;
        H_dn = [h0 + hz_dn,   h1 + 1i*h2;
                h1 - 1i*h2, h0 - hz_dn];
        E_dn = eig(H_dn);
        z_dn(i) = min(real(E_dn)); % 取最小能量值
    end
end
hold on;
for band = 1:2*Ny
    scatter(real(eigenvalues_up(band, :)), imag(eigenvalues_up(band, :)),SS,IPR_up(band,:),'filled');hold on; % 绘制每条能带
    scatter(real(eigenvalues_dn(band, :)), imag(eigenvalues_dn(band, :)),SS,IPR_dn(band,:),'filled'); hold on;% 绘制每条能带
end
% scatter(0,[1.5,0.895,-0.83,-1.517],14,'black','filled'); 
Ep1=scatter(real(z_up),imag(z_up), 30, 'r', 'filled', 'MarkerEdgeColor', 'r');hold on;
Ep2=scatter(real(z_dn),imag(z_dn), 10, 'y', 'filled', 'MarkerEdgeColor', 'y');hold on;
scatter(0,[3.034,-3.017],14,'black','filled'); hold on;
text(-0.25,3.5,'P');hold on;
text(-0.25,-3.5,'Q');hold on;
text(5.25,0.8,'EP^{\uparrow}_{1/2/3/4}');hold on;
text(5.25,-0.8,'EP^{\downarrow}_{1/2/3/4}');hold on;
% 绘制虚线箭头
quiver(real(z_up(1)),imag(z_up(1)), 6, 0.8, 1, ...   % 0表示不自动缩放
       'LineStyle', '-.', ...     % 虚线样式
       'LineWidth', 1.5, ...      % 线宽
       'Color', 'k', ...          % 颜色
       'MaxHeadSize', 0.2, ...    % 箭头大小比例
       'AutoScale', 'off'); hold on;      % 禁用自动缩放
% 绘制虚线箭头
quiver(real(z_up(1)),imag(z_up(1)), 6, -0.8, 1, ...   % 0表示不自动缩放
       'LineStyle', '-.', ...     % 虚线样式
       'LineWidth', 1.5, ...      % 线宽
       'Color', 'k', ...          % 颜色
       'MaxHeadSize', 0.2, ...    % 箭头大小比例
       'AutoScale', 'off');  hold on;     % 禁用自动缩放
xlabel('Re(E)');
ylabel('Im(E)');
colorbar;
grid on;
hold on;


h1=subplot(8,4,[20 24]);
% 找出实部为零的位置索引
[rowUp, colUp] = find(abs(real(eigenvalues_up))<0.1);  % 使用小量容差避免浮点误差
Nzero=length(rowUp);
for ct=1:Nzero
    if abs(imag(eigenvalues_up(rowUp(ct), colUp(ct))))>3
        eigenvalues_up(rowUp(ct), colUp(ct))
        plot(1:2*Ny,abs(EigWaveUp(colUp(ct),:,rowUp(ct))).^2,'r.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
legend('Spin-↑,Point P');
set(gca,'xticklabel',[],'YLim',[-0.01,0.25])
set(gca,'YAxisLocation','left')

h2=subplot(8,4,[28 32]);
[row, col] = find(abs(real(eigenvalues_dn))< 0.1);  % 使用小量容差避免浮点误差
Nzero=length(row);
for ct=1:Nzero
    if abs(imag(eigenvalues_dn(row(ct), col(ct))))>3
        plot(1:2*Ny,abs(EigWaveDn(col(ct),:,row(ct))).^2,'b.-','MarkerSize', 8,'LineWidth',1.0); % 绘制每条能带
    end
end
axis([1 2*Ny -0.01 0.25]);
set(gca,'YAxisLocation','left')
legend('Spin-↓,Point Q');
xlabel('site');
ylabel('|\psi(y)|^{2}');



set(h1,'Position',[0.75 0.25-0.005 0.2 0.2])
set(h2,'Position',[0.75 0.05-0.005 0.2 0.2])