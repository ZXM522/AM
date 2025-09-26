
clc; clear;
% 参数设置
t1 = 1.0; % 跳跃参数 t1
ta = -2.5; % 跳跃参数 ta
tb = 1.5; % 跳跃参数 tb
J =1; % 耦合常数 JN<4td=8是拓扑区，td=(ta-tb)/2=2
lambda =1.2; % 自旋轨道耦合强度 lambda,注意是文献中的1/4, HSO(k) = λ/4 sin kx2sinky2τyσz,
Nx = 40; % x 方向的元胞数
Ny = 40; % y 方向的元胞数
Nsite=2*Nx*Ny;
gama=2.0; %非厄米
SS=10;
gama_A=gama;
gama_B=gama;

%上自旋
Hup_IntraCell00=[J+1i*gama_A,-t1+1i*lambda;-t1-1i*lambda,-J-1i*gama_B]; %相同Ny,相同NX
Hup_IntraCell01=[-ta,0;-t1+1i*lambda,-tb];%相同NY，NX+1跳跃到NX；
Hup_IntraCell10=[-ta,-t1-1i*lambda;0,-tb];%相同NY，NX跳跃到NX+1；
Hup_InterCell12=[-tb,0;-t1+1i*lambda,-ta];%相同NX，NY+1跳跃到NY；
Hup_InterCell21=[-tb,-t1-1i*lambda;0,-ta];%相同NX，NY跳跃到NY+1；
Hup_InterCell13=[0,0;-t1-1i*lambda,0]; %NX+1跳跃到NX，NY+1跳跃到NY；
Hup_InterCell31=[0,-t1+1i*lambda;0,0]; %NX跳跃到NX+1，NY跳跃到NY+1；
%下自旋
Hdn_IntraCell00=[-J-1i*gama_A,-t1-1i*lambda;-t1+1i*lambda,J+1i*gama_B]; %相同Ny,相同NX
Hdn_IntraCell01=[-ta,0;-t1-1i*lambda,-tb];%相同NY，NX+1跳跃到NX；
Hdn_IntraCell10=[-ta,-t1+1i*lambda;0,-tb];%相同NY，NX跳跃到NX+1；
Hdn_InterCell12=[-tb,0;-t1-1i*lambda,-ta];%相同NX，NY+1跳跃到NY；
Hdn_InterCell21=[-tb,-t1+1i*lambda;0,-ta];%相同NX，NY跳跃到NY+1；
Hdn_InterCell13=[0,0;-t1+1i*lambda,0]; %NX+1跳跃到NX，NY+1跳跃到NY；
Hdn_InterCell31=[0,-t1-1i*lambda;0,0]; %NX跳跃到NX+1，NY跳跃到NY+1；


%大元胞之间的哈密顿量
Hup_IntraC=kron(eye(Nx),Hup_IntraCell00)+ kron(diag(ones(Nx-1, 1), 1),Hup_IntraCell01) + kron(diag(ones(Nx-1, 1), -1),Hup_IntraCell10);
Hup_InterC_01=kron(eye(Nx),Hup_InterCell12)+ kron(diag(ones(Nx-1, 1), 1),Hup_InterCell13);
Hup_InterC_10=kron(eye(Nx),Hup_InterCell21)+ kron(diag(ones(Nx-1, 1), -1),Hup_InterCell31);
Hdn_IntraC=kron(eye(Nx),Hdn_IntraCell00)+ kron(diag(ones(Nx-1, 1), 1),Hdn_IntraCell01) + kron(diag(ones(Nx-1, 1), -1),Hdn_IntraCell10);
Hdn_InterC_01=kron(eye(Nx),Hdn_InterCell12)+ kron(diag(ones(Nx-1, 1), 1),Hdn_InterCell13);
Hdn_InterC_10=kron(eye(Nx),Hdn_InterCell21)+ kron(diag(ones(Nx-1, 1), -1),Hdn_InterCell31);

%组装整体哈密顿量，上自旋和下自旋分离
Hup0=kron(eye(Ny),Hup_IntraC)+ kron(diag(ones(Ny-1, 1), 1),Hup_InterC_01) + kron(diag(ones(Ny-1, 1), -1),Hup_InterC_10);
Hdn0=kron(eye(Ny),Hdn_IntraC)+ kron(diag(ones(Ny-1, 1), 1),Hdn_InterC_01) + kron(diag(ones(Ny-1, 1), -1),Hdn_InterC_10);


% %周期边界条件
% %上自旋
% Hup0(1:2*Nx,(2*Nx*(Ny-1)+1):(2*Nx*Ny))=Hup_InterC_10;  %Y方向周期
% Hup0((2*Nx*(Ny-1)+1):(2*Nx*Ny),1:2*Nx)=Hup_InterC_01;  %Y方向周期
% for countNy=1:Ny
%     Hup0(2*Nx*countNy,2*Nx*(countNy-1)+2)=tb;            Hup0(2*Nx*(countNy-1)+2,2*Nx*countNy)=tb; 
%     Hup0(2*Nx*countNy,2*Nx*(countNy-1)+1)=t1+1i*lambda;  Hup0(2*Nx*(countNy-1)+1,2*Nx*countNy)=t1-1i*lambda;
%     Hup0(2*Nx*countNy-1,2*Nx*(countNy-1)+1)=ta;          Hup0(2*Nx*(countNy-1)+1,2*Nx*countNy-1)=ta;
% end
% %下自旋
% Hdn0(1:2*Nx,(2*Nx*(Ny-1)+1):(2*Nx*Ny))=Hdn_InterC_10;  %Y方向周期
% Hdn0((2*Nx*(Ny-1)+1):(2*Nx*Ny),1:2*Nx)=Hdn_InterC_01;  %Y方向周期
% for countNy=1:Ny
%     Hdn0(2*Nx*countNy,2*Nx*(countNy-1)+2)=tb;            Hdn0(2*Nx*(countNy-1)+2,2*Nx*countNy)=tb; 
%     Hdn0(2*Nx*countNy,2*Nx*(countNy-1)+1)=t1-1i*lambda;  Hdn0(2*Nx*(countNy-1)+1,2*Nx*countNy)=t1+1i*lambda;
%     Hdn0(2*Nx*countNy-1,2*Nx*(countNy-1)+1)=ta;          Hdn0(2*Nx*(countNy-1)+1,2*Nx*countNy-1)=ta;
% end

%% 原始哈密顿量
% Hup=Hup0;
% Hdn=Hdn0;
% Num_remove=0;

%% 去掉第一列，A子格
% FistCol=1:Ny;
% FistCol_site=(FistCol-1)*Nx*2+1;
% rows_to_remove=FistCol_site;
% cols_to_remove=FistCol_site;
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉最后一列，B子格
LastCol=1:Ny;
LastCol_site=LastCol*Nx*2;
rows_to_remove=LastCol_site;
cols_to_remove=LastCol_site;
remaining_rows = setdiff(1:Nsite, rows_to_remove);
remaining_cols = setdiff(1:Nsite, cols_to_remove);
Hup=Hup0(remaining_rows, remaining_cols);
Hdn=Hdn0(remaining_rows, remaining_cols);
Num_remove=1;

%% 去掉第一行，A子格
% FistRow=1:2:2*Nx;
% rows_to_remove=FistRow;
% cols_to_remove=FistRow;
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉最后一行，B子格
% LastRow=2:2:2*Nx; LastRow_site=LastRow+(Ny-1)*2*Nx;
% rows_to_remove=LastRow_site;
% cols_to_remove=LastRow_site;
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉第一行，第一列
% FistCol=1:Ny; FistRow=1:2:2*Nx;
% FistCol_site=[(FistCol-1)*Nx*2+1,FistRow];
% rows_to_remove=FistCol_site;
% cols_to_remove=FistCol_site;
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉最后一行，最后一列
% LastRow=2:2:2*Nx; LastRow_site=LastRow+(Ny-1)*2*Nx;
% LastCol=1:Ny; LastCol_site=LastCol*Nx*2;
% rows_to_remove=[LastRow_site,LastCol_site];
% cols_to_remove=[LastRow_site,LastCol_site];
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉第一行，最后一行
% FistRow=1:2:2*Nx; LastRow=2:2:2*Nx; LastRow_site=LastRow+(Ny-1)*2*Nx;
% rows_to_remove=[FistRow,LastRow_site];
% cols_to_remove=[FistRow,LastRow_site];
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉第一行，最后一列
% FistRow=1:2:2*Nx; 
% LastCol=1:Ny; LastCol_site=LastCol*Nx*2;
% rows_to_remove=[FistRow,LastCol_site];
% cols_to_remove=[FistRow,LastCol_site];
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;

%% 去掉最后一行，第一列
% LastRow=2:2:2*Nx; LastRow_site=LastRow+(Ny-1)*2*Nx;
% fistCol=1:Ny; fistCol_site=(fistCol-1)*Nx*2+1;
% rows_to_remove=[LastRow_site,fistCol_site];
% cols_to_remove=[LastRow_site,fistCol_site];
% remaining_rows = setdiff(1:Nsite, rows_to_remove);
% remaining_cols = setdiff(1:Nsite, cols_to_remove);
% Hup=Hup0(remaining_rows, remaining_cols);
% Hdn=Hdn0(remaining_rows, remaining_cols);
% Num_remove=1;


%% 分别就不同自旋求解本征值
[eig_up_Wave0,eig_up_vals] = eig(Hup);
[eig_dn_Wave0,eig_dn_vals] = eig(Hdn);
Eig_up=diag(eig_up_vals);
Eig_dn=diag(eig_dn_vals);
NNsite=length(Eig_up);
if Num_remove==1
    eig_up_Wave=zeros(Nsite,NNsite);
    eig_dn_Wave=zeros(Nsite,NNsite);
    idx_fill = setdiff(1:Nsite,rows_to_remove);
    eig_up_Wave(idx_fill,:)=eig_up_Wave0;
    eig_dn_Wave(idx_fill,:)=eig_dn_Wave0;
else
    eig_up_Wave=eig_up_Wave0;
    eig_dn_Wave=eig_dn_Wave0;
end
for count=1:NNsite
    IPR_up(count)=sum(abs(eig_up_Wave(:,count)).^4);
    IPR_dn(count)=sum(abs(eig_dn_Wave(:,count)).^4);
end

%%
figure;
loc=-0.17;
F1=subplot(1,2,1);
sites10= find((abs(real(Eig_up-loc))<0.5));  % 上自旋
sites1=find((imag(Eig_up(sites10)))>-0.5);
for cntSite1=1:1
    for countSite=1:Nsite
        XX=mod(countSite-1,2*Nx)+1; YY=floor((countSite-1)/(2*Nx))+1;
        LocSiteUp(countSite,1)=XX;
        LocSiteUp(countSite,2)=2*(YY-1)+mod(XX+1,2);
        LocSiteUp(countSite,3)=abs(eig_up_Wave(countSite,sites10(sites1(cntSite1)))).^2; 
    end
    scaled_Up =max(LocSiteUp(:,3), eps); 
end

loc=-0.5;
sites20=find((abs(real(Eig_dn-loc))<0.5));  % 下自旋
sites2=find(imag(Eig_dn(sites20))<0.6);
for cntSite2=1:1
    for countSite=1:Nsite
        XX=mod(countSite-1,2*Nx)+1; YY=floor((countSite-1)/(2*Nx))+1;
        LocSiteDn(countSite,1)=XX;
        LocSiteDn(countSite,2)=2*(YY-1)+mod(XX+1,2);
        LocSiteDn(countSite,3)=abs(eig_dn_Wave(countSite,sites20(sites2(cntSite2)))).^2;
    end
    scaled_Dn= max(LocSiteDn(:,3), eps); 
end

scatter(LocSiteUp(:,1), LocSiteUp(:,2), 600*scaled_Up, 'r', '^', 'filled'); hold on;
scatter(LocSiteDn(:,1), LocSiteDn(:,2), 600*scaled_Dn, 'b', 'v', 'filled'); hold on;
bubblesize([0.1, 40]);
bubblelim([0, 1]);
xlabel('n_{x}'); ylabel('n_{y}');
xlim([-1, 2*Nx+1]);  ylim([-1,2*Ny+1]);
box on;


F2=subplot(1,2,2);
scatter(real(Eig_up),imag(Eig_up),SS,IPR_up,'filled'); hold on;
scatter(real(Eig_dn),imag(Eig_dn),SS,IPR_dn,'filled'); hold on;
scatter(real(Eig_up(sites10(sites1(1)))),imag(Eig_up(sites10(sites1(1)))),'r','filled'); hold on;
scatter(real(Eig_dn(sites20(sites2(1)))),imag(Eig_dn(sites20(sites2(1)))),'b','filled'); hold on;
x1=real(Eig_up(sites10(sites1(1))))-0.1;
y1=imag(Eig_up(sites10(sites1(1))))+0.2;
x2=real(Eig_dn(sites20(sites2(1))))-0.1;
y2=imag(Eig_dn(sites20(sites2(1))))-0.2;
text(x1,y1,'M1'); hold on;
text(x1+0.1, y1-0.1, '↑', 'FontSize', 20, 'Color', 'r', 'HorizontalAlignment', 'center');
text(x2,y2,'P1'); hold on;
text(x2+0.1, y2+0.3, '↓', 'FontSize', 20, 'Color', 'b', 'HorizontalAlignment', 'center');
hcb = colorbar('eastoutside');
hcb.Title.String = 'IPR'; hcb.Title.Rotation = 0; hcb.Title.VerticalAlignment = 'bottom';
xlabel('Re(E)'); ylabel('Im(E)');box on;


set(F2,'Position',[0.3 0.3 0.4 0.4]);hold on;
set(F1,'Position',[0.1 0.1 0.8 0.8]);hold on;


