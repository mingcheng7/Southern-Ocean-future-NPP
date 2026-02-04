% Test the correlation between a few variables
clear;

% Load data
varlist = {'intpp','tos','rsntds','dfeos','sios','no3os','intppdiat'};
scalelist = [378691200;1;1;1e6;1e3;1e3;378691200];
model_abbs = {'acc','ces','cmc','cnr','gfc','gfe','ip5','ip6','mir','mhr','mlr','nlm','nmm','uke'};
model_name = {'ACCESS-ESM1-5','CESM2-WACCM','CMCC-ESM2','CNRM-ESM2-1',...
    'GFDL-CM4','GFDL-ESM4','IPSL-CM5A2-INCA','IPSL-CM6A-LR','MIROC-ES2L','MPI-ESM1-2-HR','MPI-ESM1-2-LR',...
    'NorESM2-LM','NorESM2-MM','UKESM1-0-LL'};
bft = [1.066;1.0545;1.0718;1.066;1.063;1.063;1.066;1.066;1.066;1.066;1.066;1.066;1.066;1.066];

path_data = 'D:\OneDrive - Australian National University\PhD\Project3\Regrid\';

% Read front data
frontname = {'stf','saf','pf'};
for i = 1:length(frontname)
    txtfile = ['D:\OneDrive - Australian National University\PhD\Stoichiometry\Data\Front\' frontname{i} '.txt'];
    fid = fopen(txtfile,'r');
    header = fgetl(fid);
    data = textscan(fid,'%f %f');
    fclose(fid);
    line=[];
    line(:,1) = data{1};
    line(:,2) = data{2};
    eval(['line_' frontname{i} '=line;']);
end

filename = [path_data 'historical\intpp_ACCESS-ESM1-5_historical_1995-2014.nc'];
lon = ncread(filename,'lon');
lat = ncread(filename,'lat');
[lat2,lon2] = meshgrid(lat,lon);

% Region mask
lon2p = lon2;
lon2p(lon2p>180) = lon2p(lon2p>180) - 360;
so_boundary1 = [-180,-30;180,-30];
so_boundary2 = [-180,-90;180,-90];
poly_stz = [so_boundary1;flipud(line_stf)];
poly_saz = [line_stf;flipud(line_saf)];
poly_pfz = [line_saf;flipud(line_pf)];
poly_az = [line_pf;flipud(so_boundary2)];

idx_stz = inpolygon(lon2,lat2,poly_stz(:,1),poly_stz(:,2));
idx_saz = inpolygon(lon2,lat2,poly_saz(:,1),poly_saz(:,2));
idx_pfz = inpolygon(lon2,lat2,poly_pfz(:,1),poly_pfz(:,2));
idx_az = inpolygon(lon2,lat2,poly_az(:,1),poly_az(:,2));

for i = 1:length(varlist)
    disp(['Processing ' varlist{i} ' ...'])
    for j = 1:length(model_abbs)
        filename0 = [path_data 'historical\' varlist{i} '_' model_name{j} ...
            '_historical_1995-2014.nc'];
        filename1 = [path_data 'ssp126-21ce\' varlist{i} '_' model_name{j} ...
            '_ssp126_2081-2100.nc'];
        filename2 = [path_data 'ssp585-21ce\' varlist{i} '_' model_name{j} ...
            '_ssp585_2081-2100.nc'];
        if ~isfile(filename0)
            data0 = NaN(360,60,20);
            disp(['Missing ' filename0])
        else
            data0 = squeeze(ncread(filename0,varlist{i}))*scalelist(i);
        end
        if ~isfile(filename1)
            data1 = NaN(360,60,20);
            disp(['Missing ' filename1])
        else
            data1 = squeeze(ncread(filename1,varlist{i}))*scalelist(i);
        end
        if ~isfile(filename2)
            data2 = NaN(360,60,20);
            disp(['Missing ' filename2])
        else
            data2 = squeeze(ncread(filename2,varlist{i}))*scalelist(i);
        end

        if ismember(j,[3 4 8])
            data0(253,:,:) = mean(data0([252,255],:,:),1);
            data0(254,:,:) = mean(data0([252,255],:,:),1);
            data1(253,:,:) = mean(data1([252,255],:,:),1);
            data1(254,:,:) = mean(data1([252,255],:,:),1);
            data2(253,:,:) = mean(data2([252,255],:,:),1);
            data2(254,:,:) = mean(data2([252,255],:,:),1);
        elseif j==7
            data0(259,:,:) = mean(data0([258,260],:,:),1);
            data1(259,:,:) = mean(data1([258,260],:,:),1);
            data2(259,:,:) = mean(data2([258,260],:,:),1);
        elseif j==11
            lon_fill_mhm = [327;328;328;329;329;330;330;331;331;332;332;333;333;333;...
                334;334;334;335;335;335;335;336;336;336;336;337;337;337;337;337];
            lat_fill_mhm = [24;25;26;27;28;29;30;31;32;34;35;37;38;39;41;42;43;45;46;...
                47;48;50;51;52;53;56;57;58;59;60];

            for fi = 1:length(lon_fill_mhm)
                for fj = 1:20
                    data0(lon_fill_mhm(fi),lat_fill_mhm(fi),fj) = ...
                        mean(data0([lon_fill_mhm(fi)-1,lon_fill_mhm(fi)+1],...
                        lat_fill_mhm(fi),fj));
                    data1(lon_fill_mhm(fi),lat_fill_mhm(fi),fj) = ...
                        mean(data1([lon_fill_mhm(fi)-1,lon_fill_mhm(fi)+1],...
                        lat_fill_mhm(fi),fj));
                    data2(lon_fill_mhm(fi),lat_fill_mhm(fi),fj) = ...
                        mean(data2([lon_fill_mhm(fi)-1,lon_fill_mhm(fi)+1],...
                        lat_fill_mhm(fi),fj));
                end
            end
        end

        data0ts = squeeze(nanmean(data0,3));
        data1ts = squeeze(nanmean(data1,3));
        data2ts = squeeze(nanmean(data2,3));
        data1diff = data1ts - data0ts;
        data2diff = data2ts - data0ts;

        data0_tot(:,:,j) = data0ts;
        data1_tot(:,:,j) = data1ts;
        data2_tot(:,:,j) = data2ts;
        data1diff_tot(:,:,j) = data1diff;
        data2diff_tot(:,:,j) = data2diff;
        eval([varlist{i} '0' model_abbs{j} '=data0ts;'])
        eval([varlist{i} '1' model_abbs{j} '=data1ts;'])
        eval([varlist{i} '2' model_abbs{j} '=data2ts;'])
    end
    data0_mean = squeeze(nanmean(data0_tot,3));
    data1diff_mean = squeeze(nanmean(data1diff_tot,3));
    data2diff_mean = squeeze(nanmean(data2diff_tot,3));

    eval([varlist{i} '_hist=data0_mean;'])
    eval([varlist{i} '_ssp126_diff=data1diff_mean;'])
    eval([varlist{i} '_ssp585_diff=data2diff_mean;'])
    eval([varlist{i} '_ssp126_diffp=data1diff_mean;'])
    eval([varlist{i} '_ssp585_diffp=data2diff_mean;'])
    disp(['Process of ' varlist{i} ' completed.'])
end

%%
% Calculate NPP without thermal effect
for j = 1:length(model_abbs)
    tos0 = eval(['tos0' model_abbs{j}]);
    tos1 = eval(['tos1' model_abbs{j}]);
    tos2 = eval(['tos2' model_abbs{j}]);
    intpp0 = eval(['intpp0' model_abbs{j}]);
    intpp1 = eval(['intpp1' model_abbs{j}]);
    intpp2 = eval(['intpp2' model_abbs{j}]);

    dtos1 = tos1 - tos0;
    dtos2 = tos2 - tos1;
    kft1 = bft(j).^dtos1;
    kft2 = bft(j).^dtos2;

    intpp1nt = intpp1./kft1;
    intpp2nt = intpp2./kft2;

    intpp1ntdiff = intpp1nt - intpp0;
    intpp2ntdiff = intpp2nt - intpp0;

    intpp1ntdiff_tot(:,:,j) = intpp1ntdiff;
    intpp2ntdiff_tot(:,:,j) = intpp2ntdiff;
end

intppnt_ssp126_diff = squeeze(nanmean(intpp1ntdiff_tot,3));
intppnt_ssp585_diff = squeeze(nanmean(intpp2ntdiff_tot,3));

%%
% Analyse diatom contributed NPP ratio
for j = 1:length(model_abbs)
    % Load data
    intpp0 = eval(['intpp0' model_abbs{j}]);
    intpp1 = eval(['intpp1' model_abbs{j}]);
    intpp2 = eval(['intpp2' model_abbs{j}]);
    intppdiat0 = eval(['intppdiat0' model_abbs{j}]);
    intppdiat1 = eval(['intppdiat1' model_abbs{j}]);
    intppdiat2 = eval(['intppdiat2' model_abbs{j}]);

    % Calculate ratios
    rdianpp0 = intppdiat0./intpp0*100;
    rdianpp1 = intppdiat1./intpp1*100;
    rdianpp2 = intppdiat2./intpp2*100;

    % Calculate ratio difference
    drdianpp1 = rdianpp1 - rdianpp0;
    drdianpp2 = rdianpp2 - rdianpp0;

    % Merge all models
    rdianpp0t(:,:,j) = rdianpp0;
    drdianpp1t(:,:,j) = drdianpp1;
    drdianpp2t(:,:,j) = drdianpp2;
end

rdianpp0m = nanmean(rdianpp0t,3);
rdianpp_ssp126_diff = nanmean(drdianpp1t,3);
rdianpp_ssp585_diff = nanmean(drdianpp2t,3);

%%
figure(1)
scatter(dfeos_ssp585_diffp(idx_sz),intppnt_ssp585_diff(idx_sz))
xlim([-0.1 0.1])

%%
figure(2)
scatter(dfeos_ssp585_diffp(:),intppnt_ssp585_diff(:))
xlim([-0.1 0.1])

%%
X = [(dfeos_ssp585_diff(idx_sz)),(rsntds_ssp585_diff(idx_sz))];
Y = intppnt_ssp585_diff(idx_sz);

valid = all(~isnan([X Y]), 2);
X = X(valid, :);
Y = Y(valid);

mdl = fitlm(X, Y)

Xz = zscore(X);
Yz = zscore(Y);
mdlz = fitlm(Xz, Yz)

mdl_fe = fitlm(zscore(X(:,1)), Yz);
R2_fe = mdl_fe.Rsquared.Adjusted;

mdl_rad = fitlm(zscore(X(:,2)), Yz);
R2_rad = mdl_rad.Rsquared.Adjusted;

beta = mdlz.Coefficients.Estimate;
pval = mdlz.Coefficients.pValue;
R2_joint = mdlz.Rsquared.Adjusted;

R2_fe
R2_rad
R2_joint

%%
Y_all   = intppnt_ssp585_diff;

dfe_all = dfeos_ssp585_diff;
rad_all = rsntds_ssp585_diff;
no3_all = no3os_ssp585_diff;  
si_all  = sios_ssp585_diff; 

regions = {'STZ','SAZ','PFZ','AZ'};
idxs    = {idx_stz, idx_saz, idx_pfz, idx_az};

predNames = {'dfeos','rsntds','no3','si'};

% 结果容器
out = struct();
for r = 1:numel(regions)
    reg = regions{r};
    idx = idxs{r};

    % 取区域数据（idx可为逻辑或线性索引）
    Y = Y_all(idx);
    X = [dfe_all(idx), rad_all(idx), no3_all(idx), si_all(idx)];

    % 1) 筛掉 NaN/Inf（complete-case）
    valid = all(isfinite([X Y]), 2);
    X = X(valid,:);
    Y = Y(valid);

    % 初始化输出（默认NaN，遇到退化变量不会炸）
    out(r).Region = reg;
    out(r).N = numel(Y);

    out(r).R2_joint = NaN;
    out(r).beta = nan(1, numel(predNames));
    out(r).pval = nan(1, numel(predNames));

    out(r).R2_single = nan(1, numel(predNames)); % 每个因子单独R2

    % 样本太少就跳过
    if numel(Y) < 10
        continue;
    end

    % 2) 检查是否有“常数因子”（std=0会导致zscore NaN）
    sx = std(X, 0, 1);
    sy = std(Y, 0);

    % 如果Y没变化，回归没有意义
    if sy == 0
        continue;
    end

    % 对常数因子：直接标记为NaN并从回归里剔除（统计上合理）
    keep = sx > 0;
    X_use = X(:, keep);
    names_use = predNames(keep);

    if size(X_use,2) == 0
        continue;
    end

    % 3) 标准化回归（输出可比β）
    Xz = zscore(X_use);
    Yz = zscore(Y);

    mdlz = fitlm(Xz, Yz);
    out(r).R2_joint = mdlz.Rsquared.Adjusted;

    % 把β和p按原始4个因子顺序塞回去
    beta_use = mdlz.Coefficients.Estimate(2:end);
    p_use    = mdlz.Coefficients.pValue(2:end);

    for k = 1:numel(names_use)
        j = find(strcmp(predNames, names_use{k}));
        out(r).beta(j) = beta_use(k);
        out(r).pval(j) = p_use(k);
    end

    % 4) 单因子 R2（同样做标准化Y以保持一致）
    Yz_full = zscore(Y);
    for j = 1:numel(predNames)
        xj = X(:, j);
        vj = isfinite(xj) & isfinite(Y);
        xj = xj(vj);
        yj = Yz_full(vj);

        if numel(yj) < 10 || std(xj)==0 || std(yj)==0
            out(r).R2_single(j) = NaN;
        else
            mdl1 = fitlm(zscore(xj), yj);
            out(r).R2_single(j) = mdl1.Rsquared.Adjusted;
        end
    end
end

% 5) 整理成table输出（最适合直接贴论文表）
Region = string({out.Region})';
N = [out.N]';
R2_joint = [out.R2_joint]';

beta = vertcat(out.beta);
pval = vertcat(out.pval);
R2_single = vertcat(out.R2_single);

T = table(Region, N, R2_joint, ...
    beta(:,1), pval(:,1), R2_single(:,1), ...
    beta(:,2), pval(:,2), R2_single(:,2), ...
    beta(:,3), pval(:,3), R2_single(:,3), ...
    beta(:,4), pval(:,4), R2_single(:,4), ...
    'VariableNames', {'Region','N','R2_joint', ...
    'beta_dfe','p_dfe','R2_dfe', ...
    'beta_rad','p_rad','R2_rad', ...
    'beta_no3','p_no3','R2_no3', ...
    'beta_si','p_si','R2_si'});

disp(T)
