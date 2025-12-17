%% MGDOP值计算
clc; clear; close all;
%%
Year=2024;
DOY=147;
[Month,Day]=DOY2YMD(Year,DOY);
[~,SOW,~]=JD2GPST(Calendar2JD(Year,Month,Day,0,0,0));
DOW=floor(SOW/86400);
c_light=299792458;
rng(0);
%% 卫星数据加载
[BDS_PrecPos,BDS_PrecClk]=Import_Data_BDSprec_GFZ(Year,DOY);
[BDS_BrdcPos,BDS_BrdcClk,BDS_BrdcVel]=Import_Data_BDSbrdc(Year,DOY,1);
H=sprintf('BDS_B1C_Ephemeris_2024%03d.mat',DOY);
BDS_B1C = load(['F:\Mayuzhe\Brdc_Data\Ephemeris\BDS_B1C\',H]).BDS_B1C;
[~,Pos_Ground]=GroundMonitor(); % 27个BDSBAS监测站 (陆态网站位置代替)
%%
MGDOP_doy=nan(46,86400);
VisibleNum=zeros(46,86400);
for Gt_index=15:1:86400
    Gt_time=Gt_index-1;
    Bt_index=Gt_index-14; Bt_time=Bt_index-1;
    visible=zeros(46,27); ele=zeros(46,27);
    for PRN=19:1:46
        if PRN==31, continue; end
        % 1.读取当前时刻卫星位置
        pos_p_PRN=[BDS_PrecPos(PRN,Gt_index,1),BDS_PrecPos(PRN,Gt_index,2),BDS_PrecPos(PRN,Gt_index,3)];
        clk_p_PRN=BDS_PrecClk(PRN,Gt_index);
        pos_b_PRN=[BDS_BrdcPos(PRN,3*Bt_index-2),BDS_BrdcPos(PRN,3*Bt_index-1),BDS_BrdcPos(PRN,3*Bt_index-0)];
        clk_b_PRN=BDS_BrdcClk(PRN,Bt_index);
        % 2.计算当前卫星可见监测站数目
        for monitor=1:1:27
            [visible(PRN,monitor),ele(PRN,monitor)]=Visible_Sg(pos_p_PRN,Pos_Ground(monitor,:));
        end
        VisibleNum(PRN,Gt_index)=length( find(visible(PRN,:)~=0) );
        % 3.对可见监测站数目大于4的卫星计算MGDOP
        if VisibleNum(PRN,Gt_index)>=4
            visible_index=find( visible(PRN,:)~=0 );
            Hk_ecef=zeros(27,9);  Hk_sati=zeros(27,9);
            for i =1:1:length(visible_index)
                ix=( pos_b_PRN(1)-Pos_Ground(visible_index(i),1) )/norm( pos_b_PRN-Pos_Ground(visible_index(i),:) );
                iy=( pos_b_PRN(2)-Pos_Ground(visible_index(i),2) )/norm( pos_b_PRN-Pos_Ground(visible_index(i),:) );
                iz=( pos_b_PRN(3)-Pos_Ground(visible_index(i),3) )/norm( pos_b_PRN-Pos_Ground(visible_index(i),:) );
                Hk_ecef(i,:)=[ix,iy,iz,0,0,0,-1,0,0];
            end
            Hk_gnd=Hk_ecef(1:length(visible_index),[1,2,3,7]);
            MGDOP_doy(PRN,Gt_index)=sqrt( trace(pinv(Hk_gnd'*Hk_gnd)) );
        end
    end
end
%% 精密星历计算经纬高-7d
latitude=nan(46,86400);
longitude=nan(46,86400);
for pk=19:1:46
    for i=1:1:86400
        pos_p_PRN = [BDS_PrecPos(pk,i,1),BDS_PrecPos(pk,i,2),BDS_PrecPos(pk,i,3)];
        [longitude(pk,i),latitude(pk,i),~]=Cartesian2Geodetic(pos_p_PRN(1),pos_p_PRN(2),pos_p_PRN(3));
    end
end
%%
figure('Position', [417, 175, 800, 400]);
pk=27;
i=(15:1:86400);
x=(15:1:86400)-15;
subplot(211);
plot(x,MGDOP_doy(pk,i),'LineWidth',1.0);
xlim([-100 86400+100]);
xlabel('t/s');  ylabel('MGDOP');
title(sprintf('MGDOP PRN=%02d',pk));
subplot(212);
plot(x,VisibleNum(pk,i),'LineWidth',1.0);
xlim([-100 86400]); ylim([0 30]);
xlabel('t/s');  ylabel('可见监测站数目');
title(sprintf('PRN %02d 可见监测站数目',pk));
%% 星下点轨迹绘制 - 任意连续时段
h=figure('Position',[100,200,900,450]);
World=shaperead([pwd,'\WorldMap\world map china line.shx']);
wx=[World(:).X];wy=[World(:).Y];
plot(wx,wy,'Color',[0 0 0])
xlim([-180 180]); ylim([-90 90]);
xlabel('Longtitude'); ylabel('Latitude');
hold on;
for pk=46:1:46
    % 地面站可见时的轨迹
    l1=find(VisibleNum(pk,:)>=1);
    lon1=longitude(pk,l1); lat1=latitude(pk,l1);
    h1=scatter(lon1,lat1,20,[0 1 0],'filled');
    % 地面站不可见时的轨迹
    l2=find(VisibleNum(pk,:)<1);
    lon2=longitude(pk,l2); lat2=latitude(pk,l2);
    h2=scatter(lon2,lat2,20,[1 0 0],'filled');
end
legend([h1,h2],{'地面站可见','地面站不可见'},'FontSize',15,'Location','southeast');
title(sprintf('星下点轨迹 PRN=%d',pk));