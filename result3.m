% Multi models change in map
% Relative to the historical periods: 1995-2014
% Change in three different periods: 2081-2100
% Looking at the change in nutrient concentrations and Si:N and Fe:N ratios
% in seawater

clear; 
varlist = {'no3os','sios','dfeos','intppdiat','intpp','fsfe'};
scalelist = [1e3;1e3;1e6;1;1;31557600000];
model_abbs = {'acc','ces','cmc','cnr','gfc','gfe','ip5','ip6','mir','mhr','mlr','nlm','nmm','uke'};
model_name = {'ACCESS-ESM1-5','CESM2-WACCM','CMCC-ESM2','CNRM-ESM2-1',...
    'GFDL-CM4','GFDL-ESM4','IPSL-CM5A2-INCA','IPSL-CM6A-LR','MIROC-ES2L','MPI-ESM1-2-HR','MPI-ESM1-2-LR',...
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

filename = [path_data 'historical\dfeos_ACCESS-ESM1-5_historical_1995-2014.nc'];
lon = ncread(filename,'lon');
lat = ncread(filename,'lat');
lonr = [lon;lon(1,:)];
[lat2r,lon2r] = meshgrid(lat,lonr);

% Read all data
for i = 1:length(varlist)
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

    eval([varlist{i} '_hist=data0_mean([1:360,1],:);'])
    eval([varlist{i} '_ssp126_diff=data1diff_mean([1:360,1],:);'])
    eval([varlist{i} '_ssp585_diff=data2diff_mean([1:360,1],:);'])
    eval([varlist{i} '_ssp126_diffp=data1diff_mean([1:360,1],:);'])
    eval([varlist{i} '_ssp585_diffp=data2diff_mean([1:360,1],:);'])
    disp(['Process of ' varlist{i} ' completed.'])
end

% Analyse Si:N and Fe:N ratios
for j = 1:length(model_abbs)
    % Load data
    no30 = eval(['no3os0' model_abbs{j}]);
    no31 = eval(['no3os1' model_abbs{j}]);
    no32 = eval(['no3os2' model_abbs{j}]);
    si0 = eval(['sios0' model_abbs{j}]);
    si1 = eval(['sios1' model_abbs{j}]);
    si2 = eval(['sios2' model_abbs{j}]);
    dfe0 = eval(['dfeos0' model_abbs{j}]);
    dfe1 = eval(['dfeos1' model_abbs{j}]);
    dfe2 = eval(['dfeos2' model_abbs{j}]);

    % Calculate ratios
    rsin0 = si0./no30;
    rsin1 = si1./no31;
    rsin2 = si2./no32;
    rfen0 = dfe0./no30;
    rfen1 = dfe1./no31;
    rfen2 = dfe2./no32;

    % Calculate ratio difference
    drsin1 = rsin1 - rsin0;
    drsin2 = rsin2 - rsin0;
    drfen1 = rfen1 - rfen0;
    drfen2 = rfen2 - rfen0;
    drsin1p = drsin1./rsin0*100;
    drsin2p = drsin2./rsin0*100;
    drfen1p = drfen1./rfen0*100;
    drfen2p = drfen2./rfen0*100;

    % Merge all models
    rsin0t(:,:,j) = rsin0;
    rfen0t(:,:,j) = rfen0;
    drsin1t(:,:,j) = drsin1;
    drsin2t(:,:,j) = drsin2;
    drfen1t(:,:,j) = drfen1;
    drfen2t(:,:,j) = drfen2;
    drsin1pt(:,:,j) = drsin1p;
    drsin2pt(:,:,j) = drsin2p;
    drfen1pt(:,:,j) = drfen1p;
    drfen2pt(:,:,j) = drfen2p;
end

rsin0m = nanmean(rsin0t,3);
rfen0m = nanmean(rfen0t,3);
drsin1m = nanmean(drsin1t,3);
drsin2m = nanmean(drsin2t,3);
drfen1m = nanmean(drfen1t,3);
drfen2m = nanmean(drfen2t,3);
drsin1pm = nanmean(drsin1pt,3);
drsin2pm = nanmean(drsin2pt,3);
drfen1pm = nanmean(drfen1pt,3);
drfen2pm = nanmean(drfen2pt,3);

rsin0mr = rsin0m([1:360,1],:);
rfen0mr = rfen0m([1:360,1],:);
drsin1mr = drsin1m([1:360,1],:);
drsin2mr = drsin2m([1:360,1],:);
drfen1mr = drfen1m([1:360,1],:);
drfen2mr = drfen2m([1:360,1],:);
drsin1pmr = drsin1pm([1:360,1],:);
drsin2pmr = drsin2pm([1:360,1],:);
drfen1pmr = drfen1pm([1:360,1],:);
drfen2pmr = drfen2pm([1:360,1],:);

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
drdianpp1m = nanmean(drdianpp1t,3);
drdianpp2m = nanmean(drdianpp2t,3);

rdianpp0mr = rdianpp0m([1:360,1],:);
drdianpp1mr = drdianpp1m([1:360,1],:);
drdianpp2mr = drdianpp2m([1:360,1],:);

%% Plot
fig1=figure(1);
set(gcf,'Position',[10 10 1600 900])
sp=subplot(2,4,1);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,rdianpp0mr)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 80])
text(-1.2,1.2,'(a)','FontSize',12,'FontWeight','bold')
c1=colorbar;
set(c1,'Location','westoutside','Position',[0.10, 0.67, 0.015, 0.22])
c1.Label.String = 'Diatom NPP Contribution (%)';
c1.Label.FontSize = 12;
h=title('Historical','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

sp=subplot(2,4,2);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,drdianpp1mr)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-15 15])
text(-1.2,1.2,'(b)','FontSize',12,'FontWeight','bold')
h=title('SSP1-2.6','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

sp=subplot(2,4,3);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,drdianpp2mr)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-15 15])
text(-1.2,1.2,'(c)','FontSize',12,'FontWeight','bold')
h=title('SSP5-8.5','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.67, 0.015, 0.22])
c1.Label.String = '\DeltaDiatom NPP Contribution (%)';
c1.Label.FontSize = 12;

sp=subplot(2,4,5);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,fsfe_hist)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 50])
text(-1.2,1.2,'(d)','FontSize',12,'FontWeight','bold')
c1=colorbar;
set(c1,'Location','westoutside','Position',[0.10, 0.20, 0.015, 0.22])
c1.Label.String = 'Iron Flux (mmol m^{-2} yr^{-1})';
c1.Label.FontSize = 12;

sp=subplot(2,4,6);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,fsfe_ssp126_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-10 10])
text(-1.2,1.2,'(e)','FontSize',12,'FontWeight','bold')

sp=subplot(2,4,7);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,fsfe_ssp585_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-10 10])
text(-1.2,1.2,'(f)','FontSize',12,'FontWeight','bold')

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.20, 0.015, 0.22])
c1.Label.String = '\DeltaIron Flux (mmol m^{-2} yr^{-1})';
c1.Label.FontSize = 12;

print(fig1,'D:\OneDrive - Australian National University\PhD\Project3\Figure\attempt\figs1','-djpeg','-r600');

close;
%%
fig2=figure(2);
set(gcf,'Position',[10 10 1600 1200])
sp=subplot(3,4,1);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,no3os_hist)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 30])
text(-1.2,1.2,'(a)','FontSize',12,'FontWeight','bold')
h=title('Historical','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;
c1=colorbar;
set(c1,'Location','westoutside','Position',[0.10, 0.76, 0.015, 0.15])
c1.Label.String = 'Nitrate (mmol m^{-3})';
c1.Label.FontSize = 12;

sp=subplot(3,4,2);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,no3os_ssp126_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-5 5])
text(-1.2,1.2,'(b)','FontSize',12,'FontWeight','bold')
h=title('SSP1-2.6','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

sp=subplot(3,4,3);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,no3os_ssp585_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-5 5])
text(-1.2,1.2,'(c)','FontSize',12,'FontWeight','bold')
h=title('SSP5-8.5','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;
c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.76, 0.015, 0.15])
c1.Label.String = '\DeltaNitrate (mmol m^{-3})';
c1.Label.FontSize = 12;

sp=subplot(3,4,5);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,sios_hist)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 100])
text(-1.2,1.2,'(d)','FontSize',12,'FontWeight','bold')
c1=colorbar;
set(c1,'Location','westoutside','Position',[0.10, 0.46, 0.015, 0.15])
c1.Label.String = 'Silicate (mmol m^{-3})';
c1.Label.FontSize = 12;

sp=subplot(3,4,6);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,sios_ssp126_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-20 20])
text(-1.2,1.2,'(e)','FontSize',12,'FontWeight','bold')

sp=subplot(3,4,7);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,sios_ssp585_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-20 20])
text(-1.2,1.2,'(f)','FontSize',12,'FontWeight','bold')

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.46, 0.015, 0.15])
c1.Label.String = '\DeltaSilicate (mmol m^{-3})';
c1.Label.FontSize = 12;

sp=subplot(3,4,9);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,dfeos_hist)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 1])
text(-1.2,1.2,'(g)','FontSize',12,'FontWeight','bold')
c1=colorbar;
set(c1,'Location','westoutside','Position',[0.10, 0.16, 0.015, 0.15])
c1.Label.String = 'Dissolved Iron (\mumol m^{-3})';
c1.Label.FontSize = 12;

sp=subplot(3,4,10);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,dfeos_ssp126_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-0.1 0.1])
text(-1.2,1.2,'(h)','FontSize',12,'FontWeight','bold')

sp=subplot(3,4,11);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,dfeos_ssp585_diff)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-0.1 0.1])
text(-1.2,1.2,'(i)','FontSize',12,'FontWeight','bold')

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.16, 0.015, 0.15])
c1.Label.String = '\DeltaDissolved Iron (\mumol m^{-3})';
c1.Label.FontSize = 12;

print(fig2,'D:\OneDrive - Australian National University\PhD\Project3\Figure\attempt\fig4','-djpeg','-r600');

close;