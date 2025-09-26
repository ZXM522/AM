clc; clear; 
% 固定参数
t1 = -1.0; % 跳跃参数 t1
ta = 2.5; % 跳跃参数 ta
tb = -1.5; % 跳跃参数 tb
JN = 1; 
gama_values = linspace(2.5, 5.0, 500); % γ值范围
lambda = 1.2;
td = (ta - tb)/2;
t2 = (ta - tb)/2;

% 初始化存储结构
all_solutions_up = struct('kx', {}, 'ky', {}, 'gamma', {});
all_solutions_down = struct('kx', {}, 'ky', {}, 'gamma', {});

%% ========== 计算上自旋异常点(EPs) ==========
J1 = JN/td; 
lambda0 = 4*lambda;
a = 16*t1^2 + lambda0^2; % 二次项系数恒定
b = -(4*t1^2*J1 + 2*lambda0^2 + (lambda0^2*J1)/4);
c_base = lambda0^2*(1 + J1/4); % c = c_base - gamma^2

% 遍历所有gamma值
for j = 1:length(gama_values)
    gamma_val = gama_values(j);
    c = c_base - gamma_val^2;
    discriminant = b^2 - 4*a*c;  % 计算判别式
    
    if discriminant >= 0
        x1 = (-b - sqrt(discriminant))/(2*a); % 求根
        x2 = (-b + sqrt(discriminant))/(2*a);
        xmin = max(0, J1/4);  
        xmax = min(1, 1 + J1/4); % 自变量x=cos(kx/2)^2的区间
        mky1 = abs(2*x1 - 1 - J1/2); 
        mky2 = abs(2*x2 - 1 - J1/2);  % cosky = coskx - J/2tb = 2x - 1 - J/2tb
        
        % 处理有效解
        if (x1 >= xmin && x1 <= xmax) && (x2 >= xmin && x2 <= xmax) && (mky1 <= 1) && (mky2 <= 1)
            % 处理x1的解
            kx11 = 2*acos(sqrt(x1)); kx12 = -2*acos(sqrt(x1));
            cos_kx11 = cos(kx11); cos_ky11 = cos_kx11 - J1/2;
            ky11_1 = acos(cos_ky11); ky11_2 = -acos(cos_ky11);
            
            % 处理x2的解
            kx21 = 2*acos(sqrt(x2)); kx22 = -2*acos(sqrt(x2));
            cos_kx21 = cos(kx21); cos_ky21 = cos_kx21 - J1/2;
            ky21_1 = acos(cos_ky21); ky21_2 = -acos(cos_ky21);
            
            % 存储所有8个解
            solutions = [kx11, ky11_1; kx11, ky11_2; kx12, ky11_1; kx12, ky11_2; ...
                         kx21, ky21_1; kx21, ky21_2; kx22, ky21_1; kx22, ky21_2];
            for k = 1:size(solutions, 1)
                all_solutions_up(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', gamma_val);
            end
            
        elseif (x1 >= xmin && x1 <= xmax) && (mky1 <= 1)
            % 处理x1的解
            kx11 = 2*acos(sqrt(x1)); kx12 = -2*acos(sqrt(x1));
            cos_kx11 = cos(kx11); cos_ky11 = cos_kx11 - J1/2;
            ky11_1 = acos(cos_ky11); ky11_2 = -acos(cos_ky11);
            
            % 存储4个解
            solutions = [kx11, ky11_1; kx11, ky11_2; kx12, ky11_1; kx12, ky11_2];
            for k = 1:size(solutions, 1)
                all_solutions_up(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', gamma_val);
            end
            
        elseif (x2 >= xmin && x2 <= xmax) && (mky2 <= 1)
            % 处理x2的解
            kx21 = 2*acos(sqrt(x2)); kx22 = -2*acos(sqrt(x2));
            cos_kx21 = cos(kx21); cos_ky21 = cos_kx21 - J1/2;
            ky21_1 = acos(cos_ky21); ky21_2 = -acos(cos_ky21);
            
            % 存储4个解
            solutions = [kx21, ky21_1; kx21, ky21_2; kx22, ky21_1; kx22, ky21_2];
            for k = 1:size(solutions, 1)
                all_solutions_up(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', gamma_val);
            end
        end
    end
end

%% ========== 计算下自旋异常点(EPs) ==========
J1_down = -JN/td; % J1符号相反
gamma_sign = -1;   % gamma符号相反

% 系数重新计算（J1改变影响b和c）
b_down = -(4*t1^2*J1_down + 2*lambda0^2 + (lambda0^2*J1_down)/4);
c_base_down = lambda0^2*(1 + J1_down/4); 

% 遍历所有gamma值
for j = 1:length(gama_values)
    gamma_val = gamma_sign * gama_values(j); % gamma取负值
    c = c_base_down - gamma_val^2; % 注意gamma_val已含符号
    discriminant = b_down^2 - 4*a*c;  % 计算判别式
    
    if discriminant >= 0
        x1 = (-b_down - sqrt(discriminant))/(2*a); % 求根
        x2 = (-b_down + sqrt(discriminant))/(2*a);
        xmin = max(0, J1_down/4);  
        xmax = min(1, 1 + J1_down/4);
        mky1 = abs(2*x1 - 1 - J1_down/2); 
        mky2 = abs(2*x2 - 1 - J1_down/2); 
        
        % 处理有效解
        if (x1 >= xmin && x1 <= xmax) && (x2 >= xmin && x2 <= xmax) && (mky1 <= 1) && (mky2 <= 1)
            % 处理x1的解
            kx11 = 2*acos(sqrt(x1)); kx12 = -2*acos(sqrt(x1));
            cos_kx11 = cos(kx11); cos_ky11 = cos_kx11 - J1_down/2;
            ky11_1 = acos(cos_ky11); ky11_2 = -acos(cos_ky11);
            
            % 处理x2的解
            kx21 = 2*acos(sqrt(x2)); kx22 = -2*acos(sqrt(x2));
            cos_kx21 = cos(kx21); cos_ky21 = cos_kx21 - J1_down/2;
            ky21_1 = acos(cos_ky21); ky21_2 = -acos(cos_ky21);
            
            % 存储所有8个解
            solutions = [kx11, ky11_1; kx11, ky11_2; kx12, ky11_1; kx12, ky11_2; ...
                         kx21, ky21_1; kx21, ky21_2; kx22, ky21_1; kx22, ky21_2];
            for k = 1:size(solutions, 1)
                all_solutions_down(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', -gamma_val);
            end
            
        elseif (x1 >= xmin && x1 <= xmax) && (mky1 <= 1)
            % 处理x1的解
            kx11 = 2*acos(sqrt(x1)); kx12 = -2*acos(sqrt(x1));
            cos_kx11 = cos(kx11); cos_ky11 = cos_kx11 - J1_down/2;
            ky11_1 = acos(cos_ky11); ky11_2 = -acos(cos_ky11);
            
            % 存储4个解
            solutions = [kx11, ky11_1; kx11, ky11_2; kx12, ky11_1; kx12, ky11_2];
            for k = 1:size(solutions, 1)
                all_solutions_down(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', -gamma_val);
            end
            
        elseif (x2 >= xmin && x2 <= xmax) && (mky2 <= 1)
            % 处理x2的解
            kx21 = 2*acos(sqrt(x2)); kx22 = -2*acos(sqrt(x2));
            cos_kx21 = cos(kx21); cos_ky21 = cos_kx21 - J1_down/2;
            ky21_1 = acos(cos_ky21); ky21_2 = -acos(cos_ky21);
            
            % 存储4个解
            solutions = [kx21, ky21_1; kx21, ky21_2; kx22, ky21_1; kx22, ky21_2];
            for k = 1:size(solutions, 1)
                all_solutions_down(end+1) = struct('kx', solutions(k,1), 'ky', solutions(k,2), 'gamma', -gamma_val);
            end
        end
    end
end

%% 提取数据用于绘图
% 上自旋数据
kx_up = [all_solutions_up.kx];
ky_up = [all_solutions_up.ky];
gamma_up = [all_solutions_up.gamma];

% 下自旋数据
kx_down = [all_solutions_down.kx];
ky_down = [all_solutions_down.ky];
gamma_down = [all_solutions_down.gamma];

%% 创建合并的三维图形
figure;
ax=subplot(2,3,[1 4]);

% 创建三维坐标系
hold on;
grid on;
box on;
view(-45, 30);

% 调整坐标轴比例 - 使gamma维度更高
% daspect([1, 1, 0.2]); % 设置数据纵横比，使z轴单位长度为xy轴的2倍

% 设置坐标范围
xlim([-pi, pi]);
ylim([-pi, pi]);
zlim([min(gama_values), max(gama_values)]); % 严格限制在gamma范围内
xlabel('k_x');
ylabel('k_y');
zlabel('\gamma');
% 设置坐标轴刻度
xticks([-pi, -pi/2, 0, pi/2, pi]);
xticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});
yticks([-pi, -pi/2, 0, pi/2, pi]);
yticklabels({'-\pi', '-\pi/2', '0', '\pi/2', '\pi'});

% 1. 添加二维投影（在gamma=min(gama_values)平面）
% 绘制上自旋投影
% scatter3(kx_up, ky_up, min(gama_values)*ones(size(kx_up)),...
%     20, gamma_up, 's', 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.3);
% % 绘制下自旋投影
% scatter3(kx_down, ky_down, min(gama_values)*ones(size(kx_down)),...
%     20, gamma_down, 'o', 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.3);

% 绘制上自旋投影
scatter3(kx_up, ky_up, min(gama_values)*ones(size(kx_up)),10, 'o','filled', 'MarkerFaceAlpha', 0.3);
% 绘制下自旋投影
scatter3(kx_down, ky_down, min(gama_values)*ones(size(kx_down)),10, 'o', 'filled','MarkerFaceAlpha', 0.3);



% 2. 绘制三维点（使用半透明颜色）
% 上自旋用蓝色
scatter3(kx_up, ky_up, gamma_up, 40, 'r', 'o', 'filled',...
    'MarkerFaceAlpha', 0.1, 'MarkerEdgeAlpha', 0.1); % 更透明的点
% 下自旋用红色
scatter3(kx_down, ky_down, gamma_down, 40, 'b', 'o', 'filled',...
    'MarkerFaceAlpha', 0.1, 'MarkerEdgeAlpha', 0.1); % 更透明的点

% 3. 添加gamma=3.5和4的截面平面
gamma_planes = [3.05,3.5,4,4.48];
plane_colors = [0.2 0.8 0.2;  0.2 0.8 0.2; 0.2 0.8 0.2; 0.2 0.8 0.2]; % 红色、绿色

% 创建网格
[X, Y] = meshgrid(linspace(-pi, pi, 20), linspace(-pi, pi, 20));

for i = 1:length(gamma_planes)
    Z = gamma_planes(i) * ones(size(X));
    % 使用无网格线的平面
    surf(X, Y, Z, 'FaceAlpha', 0.15, 'EdgeColor', 'none',...
         'FaceColor', plane_colors(i,:));
    
    % 标注平面
    text(pi, pi, gamma_planes(i),...
        sprintf('\\gamma = %.1f', gamma_planes(i)),...
        'FontSize', 12, 'BackgroundColor', 'white',...
        'HorizontalAlignment', 'right');
end

% 4. 添加平面与三维空间线的交点（不透明点）
% 定义接近平面的阈值
threshold = 0.004; % γ值接近平面的阈值

% 为每个平面和自旋类型添加交点
% for i = 1:length(gamma_planes)
%     plane_gamma = gamma_planes(i);
% 
%     % 上自旋交点
%     idx_up = abs(gamma_up - plane_gamma) < threshold;
%     if any(idx_up)
%         % 使用不透明的蓝色方块
%         scatter3(kx_up(idx_up), ky_up(idx_up), gamma_up(idx_up), ...
%                 80, 'r', 'o', 'filled', 'MarkerEdgeColor', 'r', 'LineWidth', 0.2);
%         scatter3(kx_up(idx_up), ky_up(idx_up), min(gama_values), ...
%                 80, 'r', 'o', 'filled', 'MarkerEdgeColor', 'r', 'LineWidth', 0.2);
%     end
% 
%     % 下自旋交点
%     idx_down = abs(gamma_down - plane_gamma) < threshold;
%     if any(idx_down)
%         % 使用不透明的红色圆圈
%         scatter3(kx_down(idx_down), ky_down(idx_down), gamma_down(idx_down), ...
%                 80, 'b', 'o', 'filled', 'MarkerEdgeColor', 'b', 'LineWidth', 0.2);
%         scatter3(kx_down(idx_down), ky_down(idx_down), min(gama_values), ...
%                 80, 'b', 'o', 'filled', 'MarkerEdgeColor', 'b', 'LineWidth', 0.2);
% 
%     end
% end

% 5. 添加图例标签
% 创建自定义图例项
h_up = scatter3(NaN, NaN, NaN, 100, 'r', 'o', 'filled', 'MarkerEdgeColor', 'k');
h_down = scatter3(NaN, NaN, NaN, 100, 'b', 'o', 'filled', 'MarkerEdgeColor', 'k');
legend([h_up, h_down], {'Spin \uparrow', 'Spin \downarrow'}, 'Location', 'best', 'FontSize', 12);

% % 6. 添加colorbar表示投影颜色
% cb = colorbar;
% 设置colorbar标题（位于顶部）
cb.Title.String = '\gamma';
cb.Title.FontSize = 12;
cb.Title.Units = 'normalized'; % 使用归一化单位
cb.Title.Position = [0.5, 1.1, 0]; % 将标题置于顶部上方
cb.Title.HorizontalAlignment = 'center'; % 居中对齐
cb.Title.VerticalAlignment = 'bottom'; % 底部对齐（相对于位置点）
% caxis([min(gama_values), max(gama_values)]); % 设置colorbar范围

% 绘制布里渊区边界（在投影平面）
% 边界线略高于投影平面
z_proj = min(gama_values) + 0.01;
plot3([-pi, pi], [-pi, -pi], z_proj*[1, 1], 'k-', 'LineWidth', 1.5);
plot3([pi, pi], [-pi, pi], z_proj*[1, 1], 'k-', 'LineWidth', 1.5);
plot3([pi, -pi], [pi, pi], z_proj*[1, 1], 'k-', 'LineWidth', 1.5);
plot3([-pi, -pi], [pi, -pi], z_proj*[1, 1], 'k-', 'LineWidth', 1.5);

% 添加高对称点
plot3(pi, pi, z_proj, 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
plot3(0, 0, z_proj, 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
plot3(pi, 0, z_proj, 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
plot3(0, pi, z_proj, 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');

% 标注高对称点
text(pi-0.2, pi-0.2, z_proj, 'M', 'FontSize', 12, 'Color', 'k', 'FontWeight', 'bold');
text(0.1, 0.1, z_proj, '\Gamma', 'FontSize', 12, 'Color', 'k', 'FontWeight', 'bold');
text(pi-0.2, 0.1, z_proj, 'X', 'FontSize', 12, 'Color', 'k', 'FontWeight', 'bold');
text(0.1, pi-0.2, z_proj, 'Y', 'FontSize', 12, 'Color', 'k', 'FontWeight', 'bold');

% 设置视角和光照
view(-45, 30);
light('Position',[1 -1 1],'Style','infinite');
lighting gouraud;
material dull;
legend([h_up, h_down], {'Spin \uparrow', 'Spin \downarrow'}, 'Location', 'best', 'FontSize', 12);





%% EP演化
subplot(2, 3, 2);
hold on;
axis equal;
xlim([-pi, pi]);
ylim([-pi, pi]);
xlabel('k_x');
ylabel('k_y');
% 绘制异常点（上下自旋用不同标记区分）
scatter(kx_up, ky_up,2,'r.')
scatter(kx_down, ky_down,2,'b.')
min_index= find(min(gamma_up));
differences = abs(gamma_up- gamma_up(min_index));
[sorted_diffs, sorted_indices] = sort(differences);
index= sorted_indices(1:4);
scatter(kx_up(index), ky_up(index), 40, gamma_up(index), 'filled', 's'); hold on;% 上自旋用方块
scatter(kx_down(index), ky_down(index), 40, gamma_down(index), 'filled', 'o'); hold on;% 下自旋用圆圈
box on;


%%
subplot(2, 3, 3);
hold on;
axis equal;
xlim([-pi, pi]);
ylim([-pi, pi]);
xlabel('k_x');
ylabel('k_y');
% 绘制虚线
scatter(kx_up, ky_up,2,'r.')
scatter(kx_down, ky_down,2,'b.')
% 绘制已走路径
differences = abs(gamma_up- 3.5);
[min_dat,min_index]= min(differences);
scatter(kx_up(1:min_index), ky_up(1:min_index),5,'g.')
scatter(kx_down(1:min_index), ky_down(1:min_index),5,'y.')
%绘制终点
[sorted_diffs, sorted_indices] = sort(differences);
index= sorted_indices(1:8);
scatter(kx_up(index), ky_up(index), 40, gamma_up(index), 'filled', 's');hold on; % 上自旋用方块
scatter(kx_down(index), ky_down(index), 40, gamma_down(index), 'filled', 'o'); hold on;% 下自旋用圆圈
box on;



%%
subplot(2, 3, 5);
hold on;
axis equal;
xlim([-pi, pi]);
ylim([-pi, pi]);
xlabel('k_x');
ylabel('k_y');
% 绘制虚线
scatter(kx_up, ky_up,2,'r.')
scatter(kx_down, ky_down,2,'b.')
% 绘制已走路径
differences = abs(gamma_up- 4);
[min_dat,min_index]= min(differences);
scatter(kx_up(1:min_index), ky_up(1:min_index),5,'g.')
scatter(kx_down(1:min_index), ky_down(1:min_index),5,'y.')
%绘制终点
[sorted_diffs, sorted_indices] = sort(differences);
index= sorted_indices(1:4);
scatter(kx_up(index), ky_up(index), 40, gamma_up(index), 'filled', 'o');hold on; % 上自旋用方块
scatter(kx_down(index), ky_down(index), 40, gamma_down(index), 'filled', 'o');hold on; % 下自旋用圆圈
box on;
title('4\uparrow EPs'); hold on;

%%
subplot(2, 3, 6);
hold on;
axis equal;
xlim([-pi, pi]);
ylim([-pi, pi]);
xlabel('k_x');
ylabel('k_y');

scatter(kx_up, ky_up,2,'r.')
scatter(kx_down, ky_down,2,'b.')
box on;
% 绘制异常点（上下自旋用不同标记区分）
% differences = abs(gamma_up- 5);
% [sorted_diffs, sorted_indices] = sort(differences);
% index= sorted_indices(1:4);
% scatter(kx_up(index), ky_up(index), 40, gamma_up(index), 'filled', 's'); % 上自旋用方块
% scatter(kx_down(index), ky_down(index), 40, gamma_down(index), 'filled', 'o'); % 下自旋用圆圈



title('4\downarrow EPs'); hold on;





