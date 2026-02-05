

figure('Position',[68 468 827 813])
m_proj('Satellite','lat',10,'lon',95,'rot',0);
[CS,CH]=m_etopo2('contourf',[-7000:250:-1000 -500 -200 -100 0 ],'edgecolor','none');
%
m_coast('patch',[0.7 0.7 0.7],'edgecolor','k'); 
m_grid('linest','none','linewidth',2,'yaxisloc','left','fontsize',20,'fontweight','bold');
set(gcf,'color','w'),
set(gca,'fontsize',30)
%
m_patch([92 99; 92 99; 92 92; 99 99],[4 4; 18 18; 4 18; 4 18],'k','linewidth',3);

%% (2) ======================================================= DUACS 

clear;clc

% Load in Data
afile = '/path/to/nrt_global_allsat_phy_l4_20240201_20240204.nc';
longitude = ncread(afile,'longitude');
latitude = ncread(afile,'latitude');
sla = ncread(afile,'sla');

% Cut DUACS
indlo = find(longitude >= 91 & longitude <= 100);
indla = find(latitude >= 3 & latitude <= 18);
slac = sla(indlo,indla);

% Correction for 'pcolor .m'
X = longitude(indlo);
Y = latitude(indla);
%
x = X-.25/2;

% M_Map
figure('Position',[235 131 965 1148])
m_proj('robinson','lon',([92 99]), 'lat',([4 17]));hold on;
m_grid('linest','none','linewidth',2,'yaxisloc','left','fontsize',20,'fontweight','bold');
set(gcf,'color','w')
m_pcolor(x,Y,slac'),shading flat
m_gshhs_h('patch',[0.7 0.7 0.7],'edgecolor','k')
set(gca,'fontsize',30)
caxis([-.35 .35])
% Add boxes
ee = 97.5;ww = 94.75;nn = 11;ss = 6;
m_patch([ww ee; ww ee; ww ww; ee ee],[ss ss; nn nn; ss nn; ss nn],'k','linewidth',3); 
%
ee = 96;ww = 94.4;nn = 13.5;ss = 11.5;
m_patch([ww ee; ww ee; ww ww; ee ee],[ss ss; nn nn; ss nn; ss nn],'k','linewidth',3); 

%% (3) ======================================================= SWOT L2 250-m

clear;clc

load coastlines
ln = 17; ls = 4; le = 99; lw = 92; % north,south,east,west limits

% ------------------------------------- Download data to Matlab 
pathname = '/path/to/swot/filelist/';
files = dir([pathname 'SWOT_L2_LR_SSH_Unsmoothed*_010_*']);
lenfiles = length(files);

for i = 1:lenfiles
    
    disp([num2str(i) ' out of ' num2str(lenfiles)])
    
    fname = [files(i).folder '/' files(i).name];
    name(i,:) = fname;
    
    % ------------------------------------------------------> RIGHT-HAND SIDE
    % Download coordinates
    lon1 = ncread(fname,'/right/longitude');lon1(lon1>180) = lon1(lon1>180)-360;
    lat1 = ncread(fname,'/right/latitude');
    
    % Conditional
    cswath = 120; % get center of SWOT (250-m product)
    lonc = lon1(cswath,:); latc = lat1(cswath,:);
    indc = find(lonc >= lw & lonc <= le & latc >= ls & latc <= ln);
    
    % Load in Subset
    lonr{i} = lon1(:,indc);
    latr{i} = lat1(:,indc);
    %
    sshr = ncread(fname,'/right/ssh_karin_2',[1 indc(1)],[size(lon1,1) length(indc)]);
    mssr = ncread(fname,'/right/mean_sea_surface_cnescls',[1 indc(1)],[size(lon1,1) length(indc)]);
    %
    % Save variables
    sr{i} = sshr - mssr;
    time{i} = ncread(fname,'/right/time',indc(1),length(indc))/60/60/24 + datenum(2000,1,1);
    clear lon1 lat1 sshr mssr
    
    % ------------------------------------------------------> LEFT-HAND SIDE
    % Download coordinates
    lon1 = ncread(fname,'/left/longitude');lon1(lon1>180) = lon1(lon1>180)-360;
    lat1 = ncread(fname,'/left/latitude');
    
    % Load in Subset
    lonl{i} = lon1(:,indc);
    latl{i} = lat1(:,indc);
    %
    sshl = ncread(fname,'/left/ssh_karin_2',[1 indc(1)],[size(lon1,1) length(indc)]);
    mssl = ncread(fname,'/left/mean_sea_surface_cnescls',[1 indc(1)],[size(lon1,1) length(indc)]);
    
    % Save variable
    sl{i} = sshl - mssl;
    clear lon1 lat1 sshl mssl lonc latc indc fname
    % ----------------------------------------------------------------------- %
    
end
save /path/to/SWOT_UnsmoothedL2_CalVal_Andaman name time lonr latr sr lonl latl sl

% ------------------------------------- Plotting all passes
figure('Position',[408 370 676 967])
for k = 1:length(time)
    
    % Get Pass
    dataL = sl{k};
    lonlk = lonl{k};
    latlk = latl{k};
    dataR = sr{k};
    lonrk = lonr{k};
    latrk = latr{k};
    
    % Simple Quality Control
    n = 3;
    % LEFT-HAND
    dataL(dataL > n | dataL < -n) = NaN;
    % RIGHT-HAND
    dataR(dataR > n | dataR < -n) = NaN;
    
    if latr{k}(5,1) > latr{k}(5,end)
        
        plot(coastlon,coastlat,'k','linewidth',3),hold on
        xlim([lw le]); ylim([ls ln])
        %
        pcolor(lonlk,latlk,dataL-nanmedian(dataL,2)),shading flat,hold on
        pcolor(lonrk,latrk,dataR-nanmedian(dataR,2)),shading flat,hold on
        %
        Y=get(gca,'ylim');set(gca,'dataaspectratio',[1 cos((Y(2)+Y(1))/2/180*pi) 1])
        
    end
    
end
caxis([-.35 .35])

% Box b zoom-in
ee = 96;ww = 94.4;nn = 13.5;ss = 11.5;
xlim([ww ee]), ylim([ss nn])

% Box c zoom-in
ee = 97.5;ww = 94.75;nn = 11;ss = 6;
xlim([ww ee]), ylim([ss nn])

%% (4) ======================================================= 1D transect
k = 15;
datestr(nanmean(time{k}))
datestr(timem(k))

% Get Pass
clear dataL lonlk latlk dataR lonrk latrk
dataL = sl{k};
lonlk = lonl{k};
latlk = latl{k};
dataR = sr{k};
lonrk = lonr{k};
latrk = latr{k};

% Detrend
n = 3;
dataL(dataL > n | dataL < -n) = NaN;
dataR(dataR > n | dataR < -n) = NaN;
DL = dataR-nanmedian(dataR,2);

% 1-D line
figure('Position',[1001 868 1124 469]);imagesc(DL);caxis([-.5 .5]);cmocean('balance')
%
nun=2460;
%
figure;plot(linspace(60,0,240),(DL(:,nun)-nanmean(DL(:,nun))).*100,'linewidth',5)
set(gcf,'color','w'),set(gca,'Layer','Top'), box on, grid on
hold on
plot([0 60],[0 0],'k')
