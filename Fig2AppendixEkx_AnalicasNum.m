clc; clear all; 

% 参数设置
t1 = -1.0; % 跳跃参数 t1
ta = 2.5; % 跳跃参数 ta
tb = -1.5; % 跳跃参数 tb
J = 1;  % 耦合常数 JN<4td=8是拓扑区，td=(ta-tb)/2=-2,t2=(ta+tb)/2=-0.5.
lambda = 1.2; % 自旋轨道耦合强度 lambda,注意是文献中的1/4, HSO(k) = λ/4 sin kx2sinky2τyσz,在新版本手稿中已经统一为4λsin kx2sinky2τyσz
Nx = 100; % x 方向的动量点数
Ny = 50; % y 方向的格点数,元胞数
gama=2.0; %非厄米
SS=10;

% y 方向的动量网格
kx= linspace(-1*pi, 1*pi, Nx); % x 方向的动量范围 [-π, π]
% kx= linspace(-0.2945, -0.294, Nx); % x 方向的动量范围 [-π, π]
% 初始化能谱存储
eigenvalues = zeros(4*Ny, Nx); % 每个 kx 对应 4*Ny 个特征值

% 构建哈密顿量并计算能谱
count1=1; count2=1;
for n = 1:Nx
    H_k=zeros(4*Nx, 4*Nx); % 初始化哈密顿量,每个 ky 对应 4*Nx 维的哈密顿量矩阵
    % y 方向的动量
    kx_val = kx(n);


    % 元胞内矩阵，上自旋
    H11_up=[J+2*ta*cos(kx_val)+1i*gama,(t1-1i*lambda)+(t1+1i*lambda)*exp(1i*kx_val);
           (t1+1i*lambda)+(t1-1i*lambda)*exp(-1i*kx_val),-J+2*tb*cos(kx_val)-1i*gama];
    H12_up=[tb,0;(t1-1i*lambda)+(t1+1i*lambda)*exp(-1i*kx_val),ta]; H21_up=H12_up';
    % 元胞内矩阵，下自旋
    H11_dn=[-J+2*ta*cos(kx_val)-1i*gama,(t1+1i*lambda)+(t1-1i*lambda)*exp(1i*kx_val);
           (t1-1i*lambda)+(t1+1i*lambda)*exp(-1i*kx_val),J+2*tb*cos(kx_val)+1i*gama];
    H12_dn=[tb,0;(t1+1i*lambda)+(t1-1i*lambda)*exp(-1i*kx_val),ta]; H21_dn=H12_dn';

    % 构建哈密顿量,基矢空间先2*Ny维的上自旋，后2*Ny的下自旋；
    Hup_k=kron(eye(Ny),H11_up)+ kron(diag(ones(Ny-1, 1), 1),H12_up) + kron(diag(ones(Ny-1, 1), -1),H21_up);
    Hdn_k=kron(eye(Ny),H11_dn)+ kron(diag(ones(Ny-1, 1), 1),H12_dn) + kron(diag(ones(Ny-1, 1), -1),H21_dn);
    H_k=kron([1,0;0,0],Hup_k)+kron([0,0;0,1],Hdn_k);


    %调节边的位置，加大的在位化学势，并使相关跳跃项为0.
    % for count=Ny*2:Ny*2:Ny*2  %去掉第一个格点或者（和）最后一个格点，改变边界位置
    %     site=count;
    %     Hup_k(site,:)=0; Hup_k(:,site)=0;  Hup_k(site,site)=20;
    %     Hdn_k(site,:)=0; Hdn_k(:,site)=0;  Hdn_k(site,site)=20;
    % end

    % 对角化哈密顿量
    [eig_Wave_up,eig_vals_up] =eig(Hup_k);     eigenvalues_up(:, n)=diag(eig_vals_up);  EigWaveUp(n,:,:)=eig_Wave_up;
    [eig_Wave_dn,eig_vals_dn] =eig(Hdn_k);     eigenvalues_dn(:, n)=diag(eig_vals_dn); EigWaveDn(n,:,:)=eig_Wave_dn;
    [eig_Wave,eig_vals] = eig(H_k);            eigenvalues(:, n) = diag(eig_vals); % 存储特征值
    for countNval=1:2*Ny
        IPR_up(countNval,n)=sum(abs(eig_Wave_up(:,countNval)).^4);
        IPR_dn(countNval,n)=sum(abs(eig_Wave_dn(:,countNval)).^4);
    end

    %解析左+右边界态能量
    
    cc=(t1-1i*lambda)+(t1+1i*lambda)*exp(-1i*kx_val);
    dd=(t1-1i*lambda)+(t1+1i*lambda)*exp(1i*kx_val);
    ld1=1-(abs(cc).^2)/(2*ta*tb)+((abs(cc))/(2*ta*tb))*sqrt(abs(cc).^2-4*ta*tb);
    ld2=1-(abs(cc).^2)/(2*ta*tb)-((abs(cc))/(2*ta*tb))*sqrt(abs(cc).^2-4*ta*tb);
    vv1=-cc'/(tb*(1-ld1)); 
    vv2=-cc'/(tb*(1-ld2));
    NNN=ta*(J+1i*gama+2*ta*cos(kx_val))*vv1+ta*dd+cc*(J+1i*gama+2*ta*cos(kx_val))*vv1^2+cc*dd*vv1-tb*dd'*vv1^2+tb*(J+1i*gama-2*tb*cos(kx_val))*vv1;
    DDD=cc*vv1^2+(ta-tb)*vv1;
    EEE1(n)=NNN/DDD;
    NNN=ta*(J+1i*gama+2*ta*cos(kx_val))*vv2+ta*dd+cc*(J+1i*gama+2*ta*cos(kx_val))*vv2^2+cc*dd*vv2-tb*dd'*vv2^2+tb*(J+1i*gama-2*tb*cos(kx_val))*vv2;
    DDD=cc*vv2^2+(ta-tb)*vv2;
    EEE2(n)=NNN/DDD;
    EEE=[EEE1(n),EEE2(n)];
    EEEdge(n,1:2)=[imag(EEE1(n)),imag(EEE2(n))];
    %###########给出特定能量边界态存在的判定条件###
    unit2=[1,0;0,1]; 
    %左边界
    % AA1=H12_up\H21_up;
    % [VectAA,ValAA]=eig(AA1);
    % ld1=ValAA(1,1);  ld2=ValAA(2,2);
    % vv1=VectAA(1,1)/VectAA(2,1);
    for cntE=1:2
        BB=H12_up\(EEE(cntE)*unit2-H11_up);
        [VecBB,ValBB0]=eig(BB);
        midBB=VecBB(1,1)/VecBB(2,1);
        if (abs(midBB/vv1)==1)
            ValBB(1)=ValBB0(1,1);  ValBB(2)=ValBB0(2,2);
        else
            ValBB(2)=ValBB0(1,1);  ValBB(1)=ValBB0(2,2);
        end
        lmd1=ValBB(1)/2+sqrt(ValBB(1)^2/4-ld1);
        lmd2=ValBB(1)/2-sqrt(ValBB(1)^2/4-ld1);
        lmd3=ValBB(2)/2+sqrt(ValBB(2)^2/4-ld2);
        lmd4=ValBB(2)/2-sqrt(ValBB(2)^2/4-ld2);
        if (abs(lmd1)<1)&&(abs(lmd2)<1)
            EventEELeft(count1)=EEE(cntE);
            count1=count1+1;
        end
        if (abs(lmd3)<1)&&(abs(lmd4)<1)
            EventEELeft(count1)=EEE(cntE);
            count1=count1+1;
        end
    end
    %右边界
    AA2=H21_up\H12_up; 
    [VectAA2,ValAA2]=eig(AA2);
    ld12=ValAA2(1,1);  ld22=ValAA2(2,2);
    vv12=VectAA2(1,1)/VectAA2(2,1); 
    for cntE=1:2
        BB=H21_up\(EEE(cntE)*unit2-H11_up);
        [VecBB,ValBB0]=eig(BB);
        midBB=VecBB(1,1)/VecBB(2,1);
        zz=abs(midBB/vv12);
        if (abs(midBB/vv12)==1)
            ValBB(1)=ValBB0(1,1);  ValBB(2)=ValBB0(2,2);
        else
            ValBB(2)=ValBB0(1,1);  ValBB(1)=ValBB0(2,2);
        end
        lmd1=ValBB(1)/2+sqrt(ValBB(1)^2/4-ld12);
        lmd2=ValBB(1)/2-sqrt(ValBB(1)^2/4-ld12);
        lmd3=ValBB(2)/2+sqrt(ValBB(2)^2/4-ld22);
        lmd4=ValBB(2)/2-sqrt(ValBB(2)^2/4-ld22);
        if (abs(lmd1)<1)&&(abs(lmd2)<1)
            EventEERight(count2)=EEE(cntE);
            count2=count2+1;
        end
        if (abs(lmd3)<1)&&(abs(lmd4)<1)
            EventEERight(count2)=EEE(cntE);
            count2=count2+1;
        end
    end
end


figure;
subplot(1,3,1)
hold on;
[min_value, min_index] = min(imag(EEE1));
for ct=1:length(kx)
    if ct>min_index
        EEEdge(ct,1:2)=[EEE1(ct),EEE2(ct)];
    else
        EEEdge(ct,1:2)=[EEE2(ct),EEE1(ct)];
    end
end

for band = 1:2*Ny
    scatter(real(eigenvalues_up(band, :)), imag(eigenvalues_up(band, :)),SS,IPR_up(band,:),'filled'); % 绘制每条能带
end
% plot(real(EEEdge(:,1)),imag(EEEdge(:,1)),'or');hold on;
% plot(real(EEEdge(:,2)),imag(EEEdge(:,2)),'og');hold on;
xlabel('Re(E)');
ylabel('Im(E)');
title(['up-spin,\lambda=',num2str(lambda),',\gamma=',num2str(gama),',ta=',num2str(ta),',tb=',num2str(tb)]);hold on;
grid on;

subplot(1,3,2)
hold on;
[min_value, min_index] = min(imag(EEE1));
for ct=1:length(kx)
    if ct>min_index
        EEEdge(ct,1:2)=[EEE1(ct),EEE2(ct)];
    else
        EEEdge(ct,1:2)=[EEE2(ct),EEE1(ct)];
    end
end

for band = 1:2*Ny
    scatter(real(eigenvalues_up(band, :)), imag(eigenvalues_up(band, :)),SS,IPR_up(band,:),'filled'); % 绘制每条能带
end
plot(real(EEEdge(:,1)),imag(EEEdge(:,1)),'or');hold on;
plot(real(EEEdge(:,2)),imag(EEEdge(:,2)),'og');hold on;
xlabel('Re(E)');
ylabel('Im(E)');
title(['up-spin,\lambda=',num2str(lambda),',\gamma=',num2str(gama),',ta=',num2str(ta),',tb=',num2str(tb)]);hold on;
grid on;


subplot(1,3,3)
% figure;
hold on;
for band = 1:2*Ny
    scatter(real(eigenvalues_up(band, :)), imag(eigenvalues_up(band, :)),SS,IPR_up(band,:),'filled'); % 绘制每条能带
end
plot(real(EventEELeft),imag(EventEELeft),'og');hold on;
plot(real(EventEERight),imag(EventEERight),'or');hold on;
xlabel('Re(E)');
ylabel('Im(E)');
title(['up-spin,\lambda=',num2str(lambda),',\gamma=',num2str(gama),',ta=',num2str(ta),',tb=',num2str(tb)]);
grid on;
hold on;

