% Multi models and centuries trends
% Using multiple year smoothing (n years)
% Make multi years trends in change, relative to the first year
clear;

% Load data
varlist = {'intpp'};
unitlist = {'g C m^{-2} yr^{-1}'};
scalelist = 378691200;
model_abbs = {'acc','ces','cmc','cnr','gfc','gfe','ip5','ip6','mir','mhm','mlm','nlm','nmm','uke'};
model_name = {'ACCESS-ESM1-5','CESM2-WACCM','CMCC-ESM2','CNRM-ESM2-1','GFDL-CM4',...
    'GFDL-ESM4','IPSL-CM5A2-INCA','IPSL-CM6A-LR','MIROC-ES2L','MPI-ESM1-2-HR','MPI-ESM1-2-LR',...
    'NorESM2-LM','NorESM2-MM','UKESM1-0-LL'};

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

filename = [path_data 'ssp126\intpp_ACCESS-ESM1-5_ssp126.nc'];
lon = ncread(filename,'lon');
lat = ncread(filename,'lat');
[lat2,lon2] = meshgrid(lat,lon);
it = 1;
time = ((2014.5+0.5*it):(2300.5-0.5*it))';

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
    data1ts_sm_diff_tot = NaN(286-it+1,5,length(model_abbs));
    data2ts_sm_diff_tot = NaN(286-it+1,5,length(model_abbs));
    for j = 1:length(model_abbs)
        filename1 = [path_data 'ssp126\' varlist{i} '_' model_name{j} ...
            '_ssp126.nc'];
        filename2 = [path_data 'ssp585\' varlist{i} '_' model_name{j} ...
            '_ssp585.nc'];
        if ~isfile(filename1)
            data1 = NaN(360,60,286);
            disp(['Missing ' filename1])
        else
            data1 = squeeze(ncread(filename1,varlist{i}))*scalelist(i);
        end

        if ~isfile(filename2)
            data2 = NaN(360,60,286);
            disp(['Missing ' filename2])
        else
            data2 = squeeze(ncread(filename2,varlist{i}))*scalelist(i);
        end

        data1(:,:,(size(data1,3)+1):286) = NaN;
        data2(:,:,(size(data2,3)+1):286) = NaN;

        if ismember(j,[3 4 8])
            data1(253,:,:) = mean(data1([252,255],:,:),1);
            data1(254,:,:) = mean(data1([252,255],:,:),1);
            data2(253,:,:) = mean(data2([252,255],:,:),1);
            data2(254,:,:) = mean(data2([252,255],:,:),1);
        elseif j==7
            data1(259,:,:) = mean(data1([258,260],:,:),1);
            data2(259,:,:) = mean(data2([258,260],:,:),1);
        elseif j==11
            lon_fill_mhm = [327;328;328;329;329;330;330;331;331;332;332;333;333;333;...
                334;334;334;335;335;335;335;336;336;336;336;337;337;337;337;337];
            lat_fill_mhm = [24;25;26;27;28;29;30;31;32;34;35;37;38;39;41;42;43;45;46;...
                47;48;50;51;52;53;56;57;58;59;60];

            for fi = 1:length(lon_fill_mhm)
                for fj = 1:20
                    data1(lon_fill_mhm(fi),lat_fill_mhm(fi),fj) = ...
                        mean(data1([lon_fill_mhm(fi)-1,lon_fill_mhm(fi)+1],...
                        lat_fill_mhm(fi),fj));
                    data2(lon_fill_mhm(fi),lat_fill_mhm(fi),fj) = ...
                        mean(data2([lon_fill_mhm(fi)-1,lon_fill_mhm(fi)+1],...
                        lat_fill_mhm(fi),fj));
                end
            end
        end

        data1ts = NaN(286,5);
        data2ts = NaN(286,5);

        for k1 = 1:size(data1,3)
            data1t = data1(:,:,k1);
            data1ts(k1,1) = sum(data1t(~isnan(data1t)).*cosd(lat2(~isnan(data1t))))...
                ./sum(cosd(lat2(~isnan(data1t))));
            data1ts(k1,2) = sum(data1t(~isnan(data1t)&idx_stz).*cosd(lat2(~isnan(data1t)&idx_stz)))...
                ./sum(cosd(lat2(~isnan(data1t)&idx_stz)));
            data1ts(k1,3) = sum(data1t(~isnan(data1t)&idx_saz).*cosd(lat2(~isnan(data1t)&idx_saz)))...
                ./sum(cosd(lat2(~isnan(data1t)&idx_saz)));
            data1ts(k1,4) = sum(data1t(~isnan(data1t)&idx_pfz).*cosd(lat2(~isnan(data1t)&idx_pfz)))...
                ./sum(cosd(lat2(~isnan(data1t)&idx_pfz)));
            data1ts(k1,5) = sum(data1t(~isnan(data1t)&idx_az).*cosd(lat2(~isnan(data1t)&idx_az)))...
                ./sum(cosd(lat2(~isnan(data1t)&idx_az)));
            data2t = data2(:,:,k1);
            data2ts(k1,1) = sum(data2t(~isnan(data2t)).*cosd(lat2(~isnan(data2t))))...
                ./sum(cosd(lat2(~isnan(data2t))));
            data2ts(k1,2) = sum(data2t(~isnan(data2t)&idx_stz).*cosd(lat2(~isnan(data2t)&idx_stz)))...
                ./sum(cosd(lat2(~isnan(data2t)&idx_stz)));
            data2ts(k1,3) = sum(data2t(~isnan(data2t)&idx_saz).*cosd(lat2(~isnan(data2t)&idx_saz)))...
                ./sum(cosd(lat2(~isnan(data2t)&idx_saz)));
            data2ts(k1,4) = sum(data2t(~isnan(data2t)&idx_pfz).*cosd(lat2(~isnan(data2t)&idx_pfz)))...
                ./sum(cosd(lat2(~isnan(data2t)&idx_pfz)));
            data2ts(k1,5) = sum(data2t(~isnan(data2t)&idx_az).*cosd(lat2(~isnan(data2t)&idx_az)))...
                ./sum(cosd(lat2(~isnan(data2t)&idx_az)));
        end

        data1ts_sm = NaN(286-it+1,5);
        data2ts_sm = NaN(286-it+1,5);
        for k2 = 1:size(data1ts_sm,1)
            data1ts_sm(k2,:) = mean(data1ts(k2:(k2+it-1),:),1);
            data2ts_sm(k2,:) = mean(data2ts(k2:(k2+it-1),:),1);
        end

        data1ts_sm_diff = data1ts_sm - data1ts_sm(1,:);
        data2ts_sm_diff = data2ts_sm - data2ts_sm(1,:);
        data1ts_sm_diff_tot(:,:,j) = data1ts_sm_diff;
        data2ts_sm_diff_tot(:,:,j) = data2ts_sm_diff;
        eval([varlist{i} '_' model_abbs{j} '_ssp126_diff_ts=data1ts_sm_diff;'])
        eval([varlist{i} '_' model_abbs{j} '_ssp585_diff_ts=data2ts_sm_diff;'])
    end
    data1ts_sm_diff_mean = squeeze(nanmean(data1ts_sm_diff_tot,3));
    data2ts_sm_diff_mean = squeeze(nanmean(data2ts_sm_diff_tot,3));
    eval([varlist{i} '_mean_ssp126_diff_ts=data1ts_sm_diff_mean;'])
    eval([varlist{i} '_mean_ssp585_diff_ts=data2ts_sm_diff_mean;'])
    disp(['Process of ' varlist{i} ' completed.'])
end

%% Plot
% Plot future trends
regionlist = {'Southern Ocean','Subtropical Zone','Subantarctic Zone','Polor Front Zone','Antarctic Zone'};
colors = {[.85 .10 .10] [.10 .30 .85] [.00 .60 .25] [.55 .10 .70] [.90 .40 .00]};
styles = {'-','--','-.'};
col_shp = {};
for c = 1:length(colors)
    for s = 1:length(styles)
        col_shp{end+1} = struct( ...
            'Color', colors{c}, ...
            'LineStyle', styles{s});
    end
end

fig = figure(1);
set(gcf,'Position',[100 100 1500 1200]);

t = tiledlayout(5,2,'TileSpacing','compact','Padding','compact');

t.Position = [.06 .18 .86 .78];

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp126_diff_ts(:,1)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp126_diff_ts(:,1)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(a)','FontWeight','bold');
set(ax,'XTickLabel',[])
h=title(ax,'SSP1-2.6','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp585_diff_ts(:,1)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp585_diff_ts(:,1)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(b)','FontWeight','bold');
set(ax,'XTickLabel',[],'YAxisLocation','right')
h=title(ax,'SSP5-8.5','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp126_diff_ts(:,2)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp126_diff_ts(:,2)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(c)','FontWeight','bold');
set(ax,'XTickLabel',[])

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp585_diff_ts(:,2)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp585_diff_ts(:,2)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(d)','FontWeight','bold');
set(ax,'XTickLabel',[],'YAxisLocation','right')

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp126_diff_ts(:,3)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp126_diff_ts(:,3)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(e)','FontWeight','bold');
set(ax,'XTickLabel',[])

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp585_diff_ts(:,3)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp585_diff_ts(:,3)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(f)','FontWeight','bold');
set(ax,'XTickLabel',[],'YAxisLocation','right')

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp126_diff_ts(:,4)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp126_diff_ts(:,4)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(g)','FontWeight','bold');
set(ax,'XTickLabel',[])

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp585_diff_ts(:,4)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp585_diff_ts(:,4)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(h)','FontWeight','bold');
set(ax,'XTickLabel',[],'YAxisLocation','right')

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp126_diff_ts(:,5)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp126_diff_ts(:,5)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(i)','FontWeight','bold');

ax = nexttile(t);
hold(ax,'on');
for k = 1:length(model_abbs)
    plot(time,eval([varlist{i} '_' model_abbs{k} '_ssp585_diff_ts(:,5)']),col_shp{k},'LineWidth',1)
end
plot(time,eval([varlist{i} '_mean_ssp585_diff_ts(:,5)']),'k-','LineWidth',1.5)
box(ax,'on');
hold(ax,'off');
xlim([2000 2300])
text(ax, 2010, 0.9*max(ylim(ax)),'(j)','FontWeight','bold');
set(ax,'YAxisLocation','right')

xlabel(t, 'Year', 'FontSize', 14, 'FontWeight','bold');

annotation('textbox',[0.06 0.4 0.3 0.1],'String','\DeltaNet Primary Production (g C m^{-2} yr^{-1})','FontSize',16,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[1 0.4 0.3 0.1],'String','\DeltaNet Primary Production (g C m^{-2} yr^{-1})','FontSize',16,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[0.53 0.76 0.2 0.1],'String','Southern Ocean','FontSize',14,'FontWeight','normal', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[0.53 0.60 0.2 0.1],'String','Subtropical Zone','FontSize',14,'FontWeight','normal', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[0.53 0.44 0.2 0.1],'String','Subantarctic Zone','FontSize',14,'FontWeight','normal', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[0.53 0.28 0.2 0.1],'String','Polar Front Zone','FontSize',14,'FontWeight','normal', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

annotation('textbox',[0.53 0.12 0.2 0.1],'String','Antarctic Zone','FontSize',14,'FontWeight','normal', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');



ax_legend = axes('Position',[.74 .02 .18 .8]);
axis(ax_legend,'off');
hold(ax_legend,'on');

h_leg = gobjects(length(model_abbs)+1,1);
for k = 1:length(model_abbs)
    h_leg(k) = plot(ax_legend, nan, nan, col_shp{k}, 'LineWidth', 1);
end
h_leg(end) = plot(ax_legend, nan, nan, 'k-', 'LineWidth', 1.5);

hold(ax_legend,'off');

lgd = legend(ax_legend,h_leg,[model_name 'Mean'],'Location','southeast','FontSize',12,'NumColumns',3);
title(lgd,'Model','FontWeight','bold')

print(fig,'D:\OneDrive - Australian National University\PhD\Project3\Figure\attempt\fig1','-djpeg','-r600');

close;
