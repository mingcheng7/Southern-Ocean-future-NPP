% Multi models change in map
% Relative to the historical periods: 1995-2014
% Change in three different periods: 2081-2100
clear;

% Load data
varlist = {'intpp','tos','rsntds'};
scalelist = [378691200;1;1];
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
lonr = [lon;lon(1,:)];
[lat2r,lon2r] = meshgrid(lat,lonr);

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

intpp1ntdiff_mean = squeeze(nanmean(intpp1ntdiff_tot,3));
intpp2ntdiff_mean = squeeze(nanmean(intpp2ntdiff_tot,3));
%%
intpp0mean = intpp_hist([1:360,1],:);
intpp1mean = intpp_ssp126_diff([1:360,1],:);
intpp2mean = intpp_ssp585_diff([1:360,1],:);
intppnt1mean = intpp1ntdiff_mean([1:360,1],:);
intppnt2mean = intpp2ntdiff_mean([1:360,1],:);
rsntds0mean = rsntds_hist([1:360,1],:);
rsntds1mean = rsntds_ssp126_diff([1:360,1],:);
rsntds2mean = rsntds_ssp585_diff([1:360,1],:);
%% Plot
fig=figure(1);
set(gcf,'Position',[10 10 1600 1200])
sp=subplot(3,4,1);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,intpp0mean)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 500])
text(-1.2,1.2,'(a)','FontSize',12,'FontWeight','bold')
h=title('Historical','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;
c1=colorbar;
set(c1,'Location','southoutside','Position',[0.14, 0.67, 0.15, 0.02])
c1.Label.String = 'NPP (g C m^{-2} yr^{-1})';
c1.Label.FontSize = 12;

sp=subplot(3,4,2);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,intpp1mean)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-30 30])
text(-1.2,1.2,'(b)','FontSize',12,'FontWeight','bold')
h=title('SSP1-2.6','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;

sp=subplot(3,4,3);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,intpp2mean)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-30 30])
text(-1.2,1.2,'(c)','FontSize',12,'FontWeight','bold')
h=title('SSP5-8.5','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.1;
c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.76, 0.015, 0.15])
c1.Label.String = '\DeltaNPP (g C m^{-2} yr^{-1})';
c1.Label.FontSize = 12;

sp=subplot(3,4,6);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,intppnt1mean)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-30 30])
text(-1.2,1.2,'(d)','FontSize',12,'FontWeight','bold')

sp=subplot(3,4,7);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,intppnt2mean)
shading flat;
colormap(sp,nclCM(103,15));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([-30 30])
text(-1.2,1.2,'(e)','FontSize',12,'FontWeight','bold')

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.46, 0.015, 0.15])
c1.Label.String = '\DeltaNPP (g C m^{-2} yr^{-1})';
c1.Label.FontSize = 12;

sp=subplot(3,4,9);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,rsntds0mean)
shading flat;
colormap(sp,nclCM(60,16));
m_line(line_stf(:,1),line_stf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_saf(:,1),line_saf(:,2),'color','k','LineStyle','--','linewi',.5)
m_line(line_pf(:,1),line_pf(:,2),'color','k','LineStyle','--','linewi',.5)
m_coast('patch','w');
m_coast('linewidth',1,'color','k');
m_grid('xtick',6,'tickdir','out','ytick',[],'linest', ...
    'none','xaxisloc','top','yaxislocation','middle','backcolor',[0.7 0.7 0.7]);
clim([0 250])
text(-1.2,1.2,'(f)','FontSize',12,'FontWeight','bold')
c1=colorbar;
set(c1,'Location','southoutside','Position',[0.14, 0.07, 0.15, 0.02])
c1.Label.String = 'Shortwave Radiation (W m^{-2})';
c1.Label.FontSize = 12;

sp=subplot(3,4,10);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,rsntds1mean)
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
text(-1.2,1.2,'(g)','FontSize',12,'FontWeight','bold')

sp=subplot(3,4,11);
pos = get(gca, 'Position'); 
set(gca, 'Position', [pos(1) pos(2) pos(3)*1.15 pos(4)*1.15]);
m_proj('stereographic','lat',-90,'long',0,'radius',60);
m_pcolor(lon2r,lat2r,rsntds2mean)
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
text(-1.2,1.2,'(h)','FontSize',12,'FontWeight','bold')

c1=colorbar;
set(c1,'Location','eastoutside','Position',[0.74, 0.16, 0.015, 0.15])
c1.Label.String = '\DeltaShortwave Radiation (W m^{-2})';
c1.Label.FontSize = 12;

annotation('textbox',[0.13 0.69 0.2 0.1],'String','NPP','FontSize',16,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');
annotation('textbox',[0.13 0.40 0.2 0.1],'String','Temperature-normalised NPP','FontSize',16,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');
annotation('textbox',[0.13 0.11 0.2 0.1],'String','Shortwave Radiation','FontSize',16,'FontWeight','bold', ...
    'HorizontalAlignment','center','VerticalAlignment','middle', 'Rotation',90,'LineStyle','none');

print(fig,'D:\OneDrive - Australian National University\PhD\Project3\Figure\attempt\fig2','-djpeg','-r600');

close;