%解析相图
%*********************%

clear; 
figure;
% 固定参数
t1 =-1;
lambda0 = 1.2;
lambda=4*lambda0;
td=-2.0;
a = 16*t1^2 + lambda^2; % 二次项系数恒定


%% 2. 理论边界（正负对称）
% 理论边界计算（支持γ正负）
JN1=linspace(0, 8.0, 1000); 
JN2=linspace(-8.0, 0, 1000); 
% 边界1：x=0处y=0 ⇒ γ=±sqrt(λ^2(1 + J/4))
gama_bound1_pos =0.5*lambda*sqrt(max(0,4 + JN1/td));
gama_bound1_neg = -gama_bound1_pos;
gama_bound1_pos2 =0.5*lambda*sqrt(max(0,4 + abs(JN2)/td));
gama_bound1_neg2 = -gama_bound1_pos2;


% 边界2：x=1处y=0 ⇒ γ=±2t1*sqrt(4 - J)
gama_bound2_pos = 2*t1*sqrt(max(0, 4 +JN1/td));
gama_bound2_neg = -gama_bound2_pos;
gama_bound2_pos2 = 2*t1*sqrt(max(0, 4 - JN2/td));
gama_bound2_neg2 = -gama_bound2_pos2;


JN6=linspace(6.5, 8.0, 1000); 
JN7=linspace(-8.0, -6.5, 1000); 
gama_bound2_pos9 = 2*t1*sqrt(max(0, 4 +JN6/td));
gama_bound2_neg9 = -gama_bound2_pos9;
gama_bound2_pos29 = 2*t1*sqrt(max(0, 4 - JN7/td));
gama_bound2_neg29 = -gama_bound2_pos29;


% % 边界3：判别式=0 ⇒ γ=±sqrt( (λ^2(1+J/4)) - (b^2)/(4a) )
JN3=linspace(-6.5, 6.5, 1000); 
disc_part = (-4*t1^2*JN3/td - 2*lambda^2 - (lambda^2*JN3/td)/4).^2;
gama_disc_pos = sqrt(max(0, (lambda^2 + (lambda^2*JN3/td)/4) - disc_part/(4*a)));
gama_disc_neg = -gama_disc_pos;

%曲线填充，改变边缘和阴影透明度
%% 区域填充
alpha_value = 0.3; % 可在此调整透明度 (0-1)

% 填充曲线1和曲线2之间的区域（上半部分）
f1=fill([JN1, fliplr(JN1)], [gama_bound2_neg, fliplr(gama_bound1_pos)], 'b', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none'); hold on;
fill([JN2, fliplr(JN2)], [gama_bound2_neg2, fliplr(gama_bound1_pos2)], 'b', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none'); hold on;

% 填充曲线1和曲线2之间的区域（下半部分）
fill([JN1, fliplr(JN1)], [gama_bound1_neg, fliplr(gama_bound2_pos)], 'b', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');
fill([JN2, fliplr(JN2)], [gama_bound1_neg2, fliplr(gama_bound2_pos2)], 'b', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');
 
% 填充曲线2和曲线3之间的区域（上半部分）
JN4=linspace(0, 6.5, 1000); JN5=linspace(-6.5, 0, 1000); 
disc_part = (-4*t1^2*JN4/td - 2*lambda^2 - (lambda^2*JN4/td)/4).^2;
gama_disc_pos41= sqrt(max(0, (lambda^2 + (lambda^2*JN4/td)/4) - disc_part/(4*a)));
gama_disc_neg42= -gama_disc_pos41;
disc_part = (-4*t1^2*JN5/td - 2*lambda^2 - (lambda^2*JN5/td)/4).^2;
gama_disc_pos51= sqrt(max(0, (lambda^2 + (lambda^2*JN5/td)/4) - disc_part/(4*a)));
gama_disc_neg52= -gama_disc_pos51;
gama_bound2_pos41 = 2*t1*sqrt(max(0, 4 +JN4/td)); 
gama_bound2_neg42= -gama_bound2_pos41;
gama_bound2_pos51= 2*t1*sqrt(max(0, 4 - JN5/td));
gama_bound2_neg52= -gama_bound2_pos51;

plot(JN1, gama_bound1_pos, 'm-', 'LineWidth', 1.5); hold on;
plot(JN1, gama_bound1_neg, 'm-', 'LineWidth', 1.5);hold on;
plot(JN2, gama_bound1_pos2, 'm-', 'LineWidth', 1.5);hold on;
plot(JN2, gama_bound1_neg2, 'm-', 'LineWidth', 1.5);hold on;
plot(JN1, gama_bound2_pos, 'b--', 'LineWidth', 0.1);hold on;
plot(JN1, gama_bound2_neg, 'b--', 'LineWidth', 0.1);hold on;
plot(JN2, gama_bound2_pos2, 'b--', 'LineWidth', 0.1);hold on;
plot(JN2, gama_bound2_neg2, 'b--', 'LineWidth', 0.1);hold on;
plot(JN6, gama_bound2_pos9, 'm-', 'LineWidth', 1.5);hold on;
plot(JN6, gama_bound2_neg9, 'm-', 'LineWidth', 1.5);hold on;
plot(JN7, gama_bound2_pos29, 'm-', 'LineWidth', 1.5);hold on;
plot(JN7, gama_bound2_neg29, 'm-', 'LineWidth', 1.5);hold on;
plot(JN3, gama_disc_pos, 'm-', 'LineWidth', 1.5);hold on;
plot(JN3, gama_disc_neg, 'm-', 'LineWidth', 1.5);hold on;




f2=fill([JN4, fliplr(JN4)], [gama_disc_pos41, fliplr(gama_bound2_neg42)], 'g', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');
fill([JN5, fliplr(JN5)], [gama_disc_pos51, fliplr(gama_bound2_neg52)], 'g', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');
fill([JN4, fliplr(JN4)], [gama_bound2_pos41, fliplr(gama_disc_neg42)], 'g', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');
fill([JN5, fliplr(JN5)], [gama_bound2_pos51, fliplr(gama_disc_neg52)], 'g', ...
    'FaceAlpha', alpha_value, 'EdgeColor', 'none');


%特定点，J=1
JJ=1;
disc_part = (-4*t1^2*JJ/td - 2*lambda^2 - (lambda^2*JJ/td)/4).^2;

PointA= sqrt(max(0, (lambda^2 + (lambda^2*JJ/td)/4) - disc_part/(4*a)));
PointB= -2*t1*sqrt(max(0, 4 +JJ/td));
PointC=0.5*lambda*sqrt(max(0,4 + JJ/td));
scatter(-JJ,[PointA,PointB,PointC],14,'black','filled')
text(-JJ+0.18,PointA,'A');
text(-JJ+0.18,PointB,'B');
text(-JJ+0.18,PointC,'C');
text(JJ+0.18,2,'M');
text(JJ+0.18,4,'N');
scatter(-JJ,[PointA,PointB,PointC],24,'black','filled')
scatter(JJ,[2,4],24,'black','filled')
% line([1, 1], [0, 6], 'LineStyle', '-.', 'Color', 'k', 'LineWidth', 1.5);
% 图形标注
xlabel('J');
ylabel('\gamma');
legend([f1,f2],'4 EPs','8 EPs')
% title(['\lambda=',num2str(lambda0)]);
axis([-9 9 -6 6]);
grid on;

text(JJ+0.18,2,'C^{\uparrow,\downarrow}=\pm1');
text(JJ+0.18,-2,'C^{\uparrow,\downarrow}=0');
text(JJ+0.18,-2,'NH SQHE');

%% 