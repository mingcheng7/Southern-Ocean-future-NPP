% Multi models change in sections
% Relative to the historical periods: 1995-2014
% Change in three different periods: 2081-2100
% Looking at the change in nutrient concentrations in seawater in sections

clear; 
varlist = {'no3','dfe','si'};
scalelist = [1e3;1e6;1e3;1;1];
model_abbs = {'acc','ces','cmc','cnr','gfc','gfe','ip5','ip6','mir','mhr','mlr','nlm','nmm','uke'};
model_name = {'ACCESS-ESM1-5','CESM2-WACCM','CMCC-ESM2','CNRM-ESM2-1',...
    'GFDL-CM4','GFDL-ESM4','IPSL-CM5A2-INCA','IPSL-CM6A-LR','MIROC-ES2L','MPI-ESM1-2-HR','MPI-ESM1-2-LR',...
    'NorESM2-LM','NorESM2-MM','UKESM1-0-LL'};
levlist = {'lev','lev','lev','lev','lev','lev','deptht','olevel','lev','lev',...
    'lev','lev','lev','lev'};

path_data = 'D:\OneDrive - Australian National University\PhD\Project3\Regrid\Section\';

% Read data
filename = [path_data 'dfe_ACCESS-ESM1-5_historical_section.nc'];
lat = ncread(filename,'lat');
lev = [0;5;10;15;20;25;30;35;40;45;50;60;70;80;90;100;120;140;160;180;200;...
    225;250;275;300;325;350;375;400;425;450;475;500;550;600;650;700;750;800;...
    850;900;950;1000;1100;1200;1300;1400;1500;1600;1700;1800;1900;2000];

% Read all data
for i = 1:length(varlist)
    for j = 1:length(model_abbs)
        filename0 = [path_data varlist{i} '_' model_name{j} ...
            '_historical_section.nc'];
        filename1 = [path_data varlist{i} '_' model_name{j} ...
            '_ssp126_section.nc'];
        filename2 = [path_data varlist{i} '_' model_name{j} ...
            '_ssp585_section.nc'];
        if ~isfile(filename0)
            data01 = NaN(90,53);
            data02 = NaN(90,53);
            data03 = NaN(90,53);
            disp(['Missing ' filename0])
        else
            data01_read = squeeze(ncread(filename0,[varlist{i} '_lon120W']))*scalelist(i);
            data02_read = squeeze(ncread(filename0,[varlist{i} '_lon20W']))*scalelist(i);
            data03_read = squeeze(ncread(filename0,[varlist{i} '_lon80E']))*scalelist(i);
            lev0 = ncread(filename0,levlist{j});
            data01 = interp1(lev0,data01_read.',lev,'linear','extrap').';
            data02 = interp1(lev0,data02_read.',lev,'linear','extrap').';
            data03 = interp1(lev0,data03_read.',lev,'linear','extrap').';
        end
        if ~isfile(filename1)
            data11 = NaN(90,53);
            data12 = NaN(90,53);
            data13 = NaN(90,53);
            disp(['Missing ' filename1])
        else
            data11_read = squeeze(ncread(filename1,[varlist{i} '_lon120W']))*scalelist(i);
            data12_read = squeeze(ncread(filename1,[varlist{i} '_lon20W']))*scalelist(i);
            data13_read = squeeze(ncread(filename1,[varlist{i} '_lon80E']))*scalelist(i);
            lev1 = ncread(filename1,levlist{j});
            data11 = interp1(lev1,data11_read.',lev,'linear','extrap').';
            data12 = interp1(lev1,data12_read.',lev,'linear','extrap').';
            data13 = interp1(lev1,data13_read.',lev,'linear','extrap').';
        end
        if ~isfile(filename2)
            data21 = NaN(90,53);
            data22 = NaN(90,53);
            data23 = NaN(90,53);
            disp(['Missing ' filename2])
        else
            data21_read = squeeze(ncread(filename2,[varlist{i} '_lon120W']))*scalelist(i);
            data22_read = squeeze(ncread(filename2,[varlist{i} '_lon20W']))*scalelist(i);
            data23_read = squeeze(ncread(filename2,[varlist{i} '_lon80E']))*scalelist(i);
            lev2 = ncread(filename2,levlist{j});
            data21 = interp1(lev2,data21_read.',lev,'linear','extrap').';
            data22 = interp1(lev2,data22_read.',lev,'linear','extrap').';
            data23 = interp1(lev2,data23_read.',lev,'linear','extrap').';
        end

        data11diff = data11-data01;
        data12diff = data12-data02;
        data13diff = data13-data03;
        data21diff = data21-data01;
        data22diff = data22-data02;
        data23diff = data23-data03;

        data01_tot(:,:,j) = data01;
        data02_tot(:,:,j) = data02;
        data03_tot(:,:,j) = data03;
        data11_tot(:,:,j) = data11;
        data12_tot(:,:,j) = data12;
        data13_tot(:,:,j) = data13;
        data21_tot(:,:,j) = data21;
        data22_tot(:,:,j) = data22;
        data23_tot(:,:,j) = data23;

        data11diff_tot(:,:,j) = data11diff;
        data12diff_tot(:,:,j) = data12diff;
        data13diff_tot(:,:,j) = data13diff;
        data21diff_tot(:,:,j) = data21diff;
        data22diff_tot(:,:,j) = data22diff;
        data23diff_tot(:,:,j) = data23diff;
    end
    data01_mean = squeeze(nanmean(data01_tot,3));
    data02_mean = squeeze(nanmean(data02_tot,3));
    data03_mean = squeeze(nanmean(data03_tot,3));
    data11_mean = squeeze(nanmean(data11_tot,3));
    data12_mean = squeeze(nanmean(data12_tot,3));
    data13_mean = squeeze(nanmean(data13_tot,3));
    data21_mean = squeeze(nanmean(data21_tot,3));
    data22_mean = squeeze(nanmean(data22_tot,3));
    data23_mean = squeeze(nanmean(data23_tot,3));

    data11diff_mean = squeeze(nanmean(data11diff_tot,3));
    data12diff_mean = squeeze(nanmean(data12diff_tot,3));
    data13diff_mean = squeeze(nanmean(data13diff_tot,3));
    data21diff_mean = squeeze(nanmean(data21diff_tot,3));
    data22diff_mean = squeeze(nanmean(data22diff_tot,3));
    data23diff_mean = squeeze(nanmean(data23diff_tot,3));
    eval([varlist{i} '_lon120W_hist=data01_mean;'])
    eval([varlist{i} '_lon20W_hist=data02_mean;'])
    eval([varlist{i} '_lon80E_hist=data03_mean;'])
    eval([varlist{i} '_lon120W_ssp126_diff=data11diff_mean;'])
    eval([varlist{i} '_lon20W_ssp126_diff=data12diff_mean;'])
    eval([varlist{i} '_lon80E_ssp126_diff=data13diff_mean;'])
    eval([varlist{i} '_lon120W_ssp585_diff=data21diff_mean;'])
    eval([varlist{i} '_lon20W_ssp585_diff=data22diff_mean;'])
    eval([varlist{i} '_lon80E_ssp585_diff=data23diff_mean;'])
    disp(['Process of ' varlist{i} ' completed.'])
    if ismember(i,[4 5])
        eval([varlist{i} '_lon120W_ssp126=data11_mean;'])
        eval([varlist{i} '_lon20W_ssp126=data12_mean;'])
        eval([varlist{i} '_lon80E_ssp126=data13_mean;'])
        eval([varlist{i} '_lon120W_ssp585=data21_mean;'])
        eval([varlist{i} '_lon20W_ssp585=data22_mean;'])
        eval([varlist{i} '_lon80E_ssp585=data23_mean;'])
    end
end

[lat2,lev2] = ndgrid(lat,lev);


%% All sections only SSP5-8.5
fig4=figure(4);
set(gcf,'Position',[10 10 1800 1200])
sp=subplot(3,3,1);
pcolor(lat2,lev2,no3_lon120W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
h=title('Pacific-120°W','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.2;
clim([-6 6])
text(-80,-200,'(a)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),no3_lon120W_hist(1:61,:),[5 10 15 20 25 30 35],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,2);
pcolor(lat2,lev2,no3_lon20W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
h=title('Atlantic-20°W','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.2;
clim([-6 6])
text(-80,-200,'(b)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),no3_lon20W_hist(1:61,:),[5 10 15 20 25 30 35],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,3);
pcolor(lat2,lev2,no3_lon80E_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
h=title('Indian-80°E','FontSize',14);
set(h,'Units','normalized')
h.Position(2) = 1.2;
c1=colorbar;
clim([-6 6])
set(c1,'Location','eastoutside','Position',[0.92, 0.74, 0.015, 0.15])
c1.Label.String = '\DeltaNitrate (mmol m^{-3})';
c1.Label.FontSize = 12;
text(-80,-200,'(c)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),no3_lon80E_hist(1:61,:),[5 10 15 20 25 30 35],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,4);
pcolor(lat2,lev2,si_lon120W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,16))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
clim([-15 15])
text(-80,-200,'(d)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),si_lon120W_hist(1:61,:),[20 40 60 80 100 120 140],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,5);
pcolor(lat2,lev2,si_lon20W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
clim([-15 15])
text(-80,-200,'(e)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),si_lon20W_hist(1:61,:),[20 40 60 80 100 120 140],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,6);
pcolor(lat2,lev2,si_lon80E_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
c1=colorbar;
clim([-15 15])
set(c1,'Location','eastoutside','Position',[0.92, 0.44, 0.015, 0.15])
c1.Label.String = '\DeltaSilicate (mmol m^{-3})';
c1.Label.FontSize = 12;
text(-80,-200,'(f)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),si_lon80E_hist(1:61,:),[20 40 60 80 100 120 140],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,7);
pcolor(lat2,lev2,dfe_lon120W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,16))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
clim([-0.08 0.08])
text(-80,-200,'(g)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),dfe_lon120W_hist(1:61,:),[0.1 0.2 0.3 0.4 0.5 0.6],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,8);
pcolor(lat2,lev2,dfe_lon20W_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
clim([-0.08 0.08])
text(-80,-200,'(h)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),dfe_lon20W_hist(1:61,:),[0.1 0.2 0.3 0.4 0.5 0.6],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

sp=subplot(3,3,9);
pcolor(lat2,lev2,dfe_lon80E_ssp585_diff)
shading interp;
colormap(sp,nclCM(103,15))
set(gca,'YDir','reverse','XAxisLocation','top','Layer','top')
xlim([-75 -30])
% ylim([0 1000])
xlabel('Latitude (°S)')
ylabel('Depth (m)')
c1=colorbar;
clim([-0.08 0.08])
set(c1,'Location','eastoutside','Position',[0.92, 0.14, 0.015, 0.15])
c1.Label.String = '\DeltaDissolved Iron (\mumol m^{-3})';
c1.Label.FontSize = 12;
c1.Ticks = -0.08:0.04:0.08;
text(-80,-200,'(i)','FontSize',12,'FontWeight','bold')
hold on;
[C,h]=contour(lat2(1:61,:),lev2(1:61,:),dfe_lon80E_hist(1:61,:),[0.1 0.2 0.3 0.4 0.5 0.6],'k--','LineWidth',1);
clabel(C,h,'FontSize',9,'Color','k','LabelSpacing',300)

print(fig4,'D:\OneDrive - Australian National University\PhD\Project3\Figure\attempt\fig-allsec','-djpeg','-r600');

close;

%%

function sigma = compute_sigma(Z,Lat,lon0,SP,thetao)
p = gsw_p_from_z(Z,Lat);

Lon = lon0 + zeros(size(p));
SA = gsw_SA_from_SP(SP,p,Lon,Lat);

CT = gsw_CT_from_pt(SA,thetao);

sigma = gsw_sigma0(SA,CT);
end