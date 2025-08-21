%% Code to compute 3D travelling wave strength and analysis of correlations to personality trait data for the study:
% Bailey NW, Bonfim Pacheco L, Smillie L. Cortical travelling waves relate to variation in personality traits. Imaging Neuroscience (2025). 

% (please cite this study if you use any of this code).

% (also please note that while the pattern and significance of 
% results should be consistent, exact values may deviate slightly 
% from those reported in the article, due to the use of permutation 
% nulls)

%% Copyright (C) (2025) Neil Bailey

%     This program is free software: you can redistribute it and/or modify
%     it under the terms of the GNU General Public License as published by
%     the Free Software Foundation, either version 3 of the License, or
%     any later version.
% 
%     This program is distributed in the hope that it will be useful,
%     but WITHOUT ANY WARRANTY; without even the implied warranty of
%     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%     GNU General Public License for more details.
% 
%     You should have received a copy of the GNU General Public License
%     along with this program.  If not, see https://www.gnu.org/licenses/.

%%
compute_ctws_again=1;
N_surrogates_per_trial=100;
null_shuffles=5000;
f1=8;
f2=13;
samplingRate=512;

if compute_ctws_again==1

    % load data from 3D matrix of time-series data for each participant:
    load('C:\Data_Analysis\Personality_and_CTWs\Data\Personality_EEG_CTW_data_part1.mat');
    load('C:\Data_Analysis\Personality_and_CTWs\Data\Personality_EEG_CTW_data_part2.mat');
    load('C:\Data_Analysis\Personality_and_CTWs\Data\Personality_EEG_CTW_data_part3.mat');

    data_for_travelling_waves(1:100,1)=data_for_travelling_waves_part1;
    data_for_travelling_waves(101:200,1)=data_for_travelling_waves_part2;
    data_for_travelling_waves(201:296,1)=data_for_travelling_waves_part3;
    
    for filenumber=1:size(data_for_travelling_waves,1)
        filenumber
        tic
        trialData=data_for_travelling_waves(filenumber,1).trials(:,:,:,:);
        for tt=1:size(trialData,4)

            %% real data:
            data=trialData(:,:,:,tt);
            durationSignal=size(data,3)/samplingRate;
            dF = 1/durationSignal;                   
            fx = -samplingRate/2:dF:samplingRate/2-dF;  
            sbj3DFFT=abs(fftshift(fftn(data)));
            wave_strength(filenumber).real(tt,:,:,:)=sbj3DFFT;

            %% surrogate data:
            clear nulls
            for surrogates=1:N_surrogates_per_trial
                data=trialData(randperm(size(trialData,1)),randperm(size(trialData,2)),:,tt);
                sbj3DFFT=abs(fftshift(fftn(data)));
                nulls(:,:,:,surrogates)=sbj3DFFT;
            end
            wave_strength(filenumber).null(tt,:,:,:)=mean(nulls,4);
         
        end
        toc
    end
    
    % Calculate decibal values:
    for filenumber=1:size(wave_strength,2) % for each participant
        for column=1:7 % for each sagital electrode row
            for row=1:5 % for each lateral electrode row
                for z=1:size(wave_strength(filenumber).null,4) % for each frequency
                    wave_strength_3D(filenumber,column,row,z)=squeeze(prctile(10*log10(wave_strength(filenumber).real(:,column,row,z)./wave_strength(filenumber).null(:,column,row,z)),75,'all'));
                end
            end
        end
    end
    
    wave_strength_3D_alpha_only=wave_strength_3D(:,:,:,fx>=f1 & fx<=f2); % select just the alpha frequencies
    load("C:\Data_Analysis\Personality_and_CTWs\Data\personality_trait_table.mat"); % load personality trait data

end

% Compute correlations between personality trait scores and cortical
% travelling alpha waves at each spatial and temporal frequency:
for FBW=1:size(wave_strength_3D_alpha_only,2)
    for column=1:size(wave_strength_3D_alpha_only,3)
        for z=1:size(wave_strength_3D_alpha_only,4)
            [rho,pval] = corr(wave_strength_3D_alpha_only(:,FBW,column,z),personality_trait_table.OpenIntellect,'Type','Spearman');
            stats_3D.r_value_OpenIntel(FBW,column,z)=rho;
            stats_3D.p_value_OpenIntel(FBW,column,z)=pval;
        end
    end
end
for FBW=1:size(wave_strength_3D_alpha_only,2)
    for column=1:size(wave_strength_3D_alpha_only,3)
        for z=1:size(wave_strength_3D_alpha_only,4)
            [rho,pval] = corr(wave_strength_3D_alpha_only(:,FBW,column,z),personality_trait_table.Agreeableness,'Type','Spearman');
            stats_3D.r_value_Agreeableness(FBW,column,z)=rho;
            stats_3D.p_value_Agreeableness(FBW,column,z)=pval;
        end
    end
end
for FBW=1:size(wave_strength_3D_alpha_only,2)
    for column=1:size(wave_strength_3D_alpha_only,3)
        for z=1:size(wave_strength_3D_alpha_only,4)
            [rho,pval] = corr(wave_strength_3D_alpha_only(:,FBW,column,z),personality_trait_table.Neuroticism,'Type','Spearman');
            stats_3D.r_value_Neuroticism(FBW,column,z)=rho;
            stats_3D.p_value_Neuroticism(FBW,column,z)=pval;
        end
    end
end
for FBW=1:size(wave_strength_3D_alpha_only,2)
    for column=1:size(wave_strength_3D_alpha_only,3)
        for z=1:size(wave_strength_3D_alpha_only,4)
            [rho,pval] = corr(wave_strength_3D_alpha_only(:,FBW,column,z),personality_trait_table.Conscientiousness,'Type','Spearman');
            stats_3D.r_value_Conscientiousness(FBW,column,z)=rho;
            stats_3D.p_value_Conscientiousness(FBW,column,z)=pval;
        end
    end
end
for FBW=1:size(wave_strength_3D_alpha_only,2)
    for column=1:size(wave_strength_3D_alpha_only,3)
        for z=1:size(wave_strength_3D_alpha_only,4)
            [rho,pval] = corr(wave_strength_3D_alpha_only(:,FBW,column,z),personality_trait_table.Extraversion,'Type','Spearman');
            stats_3D.r_value_Extraversion(FBW,column,z)=rho;
            stats_3D.p_value_Extraversion(FBW,column,z)=pval;
        end
    end
end

%% Compute cluster based statistics:

% turn all non-significant points into 0's for real r values:
clustering.r_value_Agreeableness=stats_3D.r_value_Agreeableness;
clustering.r_value_Agreeableness(stats_3D.p_value_Agreeableness>0.05)=0;
clustering.r_value_OpenIntel=stats_3D.r_value_OpenIntel;
clustering.r_value_OpenIntel(stats_3D.p_value_OpenIntel>0.05)=0;
clustering.r_value_Neuroticism=stats_3D.r_value_Neuroticism;
clustering.r_value_Neuroticism(stats_3D.p_value_Neuroticism>0.05)=0;
clustering.r_value_Extraversion=stats_3D.r_value_Extraversion;
clustering.r_value_Extraversion(stats_3D.p_value_Extraversion>0.05)=0;
clustering.r_value_Conscientiousness=stats_3D.r_value_Conscientiousness;
clustering.r_value_Conscientiousness(stats_3D.p_value_Conscientiousness>0.05)=0;

% construct maps to test for clusters of neighbouring cells that are
% significant, which include two neighbouring spatial cells and two
% neighbouring frequencies (8 cubes with 3 cells of interest in each):

convol_map{1}(:,:,1) = [0 0 0; 0 1 0; 0 0 0];
convol_map{1}(:,:,2) = [0 1 0; 0 1 0; 0 0 0];
convol_map{1}(:,:,3) = [0 0 0; 0 0 0; 0 0 0];
convol_map{2}(:,:,1) = [0 0 0; 0 1 0; 0 0 0];
convol_map{2}(:,:,2) = [0 0 0; 1 1 0; 0 0 0];
convol_map{2}(:,:,3) = [0 0 0; 0 0 0; 0 0 0];
convol_map{3}(:,:,1) = [0 0 0; 0 1 0; 0 0 0];
convol_map{3}(:,:,2) = [0 0 0; 0 1 0; 0 1 0];
convol_map{3}(:,:,3) = [0 0 0; 0 0 0; 0 0 0];
convol_map{4}(:,:,1) = [0 0 0; 0 1 0; 0 0 0];
convol_map{4}(:,:,2) = [0 0 0; 0 1 1; 0 0 0];
convol_map{4}(:,:,3) = [0 0 0; 0 0 0; 0 0 0];
convol_map{5}(:,:,1) = [0 0 0; 0 0 0; 0 0 0];
convol_map{5}(:,:,2) = [0 1 0; 0 1 0; 0 0 0];
convol_map{5}(:,:,3) = [0 0 0; 0 1 0; 0 0 0];
convol_map{6}(:,:,1) = [0 0 0; 0 0 0; 0 0 0];
convol_map{6}(:,:,2) = [0 0 0; 1 1 0; 0 0 0];
convol_map{6}(:,:,3) = [0 0 0; 0 1 0; 0 0 0];
convol_map{7}(:,:,1) = [0 0 0; 0 0 0; 0 0 0];
convol_map{7}(:,:,2) = [0 0 0; 0 1 0; 0 1 0];
convol_map{7}(:,:,3) = [0 0 0; 0 1 0; 0 0 0];
convol_map{8}(:,:,1) = [0 0 0; 0 0 0; 0 0 0];
convol_map{8}(:,:,2) = [0 0 0; 0 1 1; 0 0 0];
convol_map{8}(:,:,3) = [0 0 0; 0 1 0; 0 0 0];

%% ELIMINATE CLUSTERS THAT DID NOT PASS OUR REQUIREMENTS:
% replace clusters that are smaller than 3 or don't contain neighbouring
% spatial or frequency cells with 0 for all cells in the cluster:
Clusters_to_remove=[];
CC = bwconncomp(stats_3D.p_value_Neuroticism<0.05,6); % convert 3D matrix into binary
Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
for c=1:size(Clusters,1)
    UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
    UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
    UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
    % if the cluster doesn't contain neighbouring spatial or frequency
    % cells, eliminate from the list:
    if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
        Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
    end
end
if size(Clusters_to_remove,1)>0
    Clusters(Clusters_to_remove,:)=[];
end
% obtain new list of only r-values found within a sig cluster:
cluster_statistics.r_value_Neuroticism=zeros(size(clustering.r_value_Neuroticism));
for c=1:size(Clusters,1)
    for i=1:size(Clusters.VoxelList{c,1},1)
        index1=Clusters.VoxelList{c,1} (i,1);  
        index2=Clusters.VoxelList{c,1} (i,2);  
        index3=Clusters.VoxelList{c,1} (i,3);  
        cluster_statistics.r_value_Neuroticism(index2,index1,index3)=clustering.r_value_Neuroticism(index2,index1,index3);  
    end
end
Clusters_to_remove=[];
CC = bwconncomp(stats_3D.p_value_Agreeableness<0.05,6); % convert 3D matrix into binary
Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
for c=1:size(Clusters,1)
    UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
    UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
    UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
    % if the cluster doesn't contain neighbouring spatial or frequency
    % cells, eliminate from the list:
    if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
        Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
    end
end
if size(Clusters_to_remove,1)>0
    Clusters(Clusters_to_remove,:)=[];
end
% obtain new list of only r-values found within a sig cluster:
cluster_statistics.r_value_Agreeableness=zeros(size(clustering.r_value_Agreeableness));
for c=1:size(Clusters,1)
    for i=1:size(Clusters.VoxelList{c,1},1)
        index1=Clusters.VoxelList{c,1} (i,1);  
        index2=Clusters.VoxelList{c,1} (i,2);  
        index3=Clusters.VoxelList{c,1} (i,3);  
        cluster_statistics.r_value_Agreeableness(index2,index1,index3)=clustering.r_value_Agreeableness(index2,index1,index3);  
    end
end
Clusters_to_remove=[];
CC = bwconncomp(stats_3D.p_value_OpenIntel<0.05,6); % convert 3D matrix into binary
Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
for c=1:size(Clusters,1)
    UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
    UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
    UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
    % if the cluster doesn't contain neighbouring spatial or frequency
    % cells, eliminate from the list:
    if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
        Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
    end
end
if size(Clusters_to_remove,1)>0
    Clusters(Clusters_to_remove,:)=[];
end
% obtain new list of only r-values found within a sig cluster:
cluster_statistics.r_value_OpenIntel=zeros(size(clustering.r_value_OpenIntel));
for c=1:size(Clusters,1)
    for i=1:size(Clusters.VoxelList{c,1},1)
        index1=Clusters.VoxelList{c,1} (i,1);  
        index2=Clusters.VoxelList{c,1} (i,2);  
        index3=Clusters.VoxelList{c,1} (i,3);  
        cluster_statistics.r_value_OpenIntel(index2,index1,index3)=clustering.r_value_OpenIntel(index2,index1,index3);  
    end
end
Clusters_to_remove=[];
CC = bwconncomp(stats_3D.p_value_Extraversion<0.05,6); % convert 3D matrix into binary
Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
for c=1:size(Clusters,1)
    UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
    UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
    UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
    % if the cluster doesn't contain neighbouring spatial or frequency
    % cells, eliminate from the list:
    if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
        Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
    end
end
if size(Clusters_to_remove,1)>0
    Clusters(Clusters_to_remove,:)=[];
end
% obtain new list of only r-values found within a sig cluster:
cluster_statistics.r_value_Extraversion=zeros(size(clustering.r_value_Extraversion));
for c=1:size(Clusters,1)
    for i=1:size(Clusters.VoxelList{c,1},1)
        index1=Clusters.VoxelList{c,1} (i,1);  
        index2=Clusters.VoxelList{c,1} (i,2);  
        index3=Clusters.VoxelList{c,1} (i,3);  
        cluster_statistics.r_value_Extraversion(index2,index1,index3)=clustering.r_value_Extraversion(index2,index1,index3);  
    end
end
Clusters_to_remove=[];
CC = bwconncomp(stats_3D.p_value_Conscientiousness<0.05,6); % convert 3D matrix into binary
Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
for c=1:size(Clusters,1)
    UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
    UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
    UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
    % if the cluster doesn't contain neighbouring spatial or frequency
    % cells, eliminate from the list:
    if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
        Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
    end
end
if size(Clusters_to_remove,1)>0
    Clusters(Clusters_to_remove,:)=[];
end
% obtain new list of only r-values found within a sig cluster:
cluster_statistics.r_value_Conscientiousness=zeros(size(clustering.r_value_Conscientiousness));
for c=1:size(Clusters,1)
    for i=1:size(Clusters.VoxelList{c,1},1)
        index1=Clusters.VoxelList{c,1} (i,1);  
        index2=Clusters.VoxelList{c,1} (i,2);  
        index3=Clusters.VoxelList{c,1} (i,3);  
        cluster_statistics.r_value_Conscientiousness(index2,index1,index3)=clustering.r_value_Conscientiousness(index2,index1,index3);  
    end
end

% obtain the maximum of summed neighbour clusters for each personality factor, for each map separately:
for map=1:8
    real_r_value_Agreeableness_conv_max(map)=max(abs(convn(cluster_statistics.r_value_Agreeableness,convol_map{map},'same')),[],'all');
    real_r_value_OpenIntel_conv_max(map)=max(abs(convn(cluster_statistics.r_value_OpenIntel,convol_map{map},'same')),[],'all');
    real_r_value_Neuroticism_conv_max(map)=max(abs(convn(cluster_statistics.r_value_Neuroticism,convol_map{map},'same')),[],'all');
    real_r_value_Extraversion_conv_max(map)=max(abs(convn(cluster_statistics.r_value_Extraversion,convol_map{map},'same')),[],'all');
    real_r_value_Conscientiousness_conv_max(map)=max(abs(convn(cluster_statistics.r_value_Conscientiousness,convol_map{map},'same')),[],'all');
end
% obtain the max over all maps:
real_r_value_Agreeableness_conv_max=max(abs(real_r_value_Agreeableness_conv_max));
real_r_value_OpenIntel_conv_max=max(abs(real_r_value_OpenIntel_conv_max));
real_r_value_Neuroticism_conv_max=max(abs(real_r_value_Neuroticism_conv_max));
real_r_value_Extraversion_conv_max=max(abs(real_r_value_Extraversion_conv_max));
real_r_value_Conscientiousness_conv_max=max(abs(real_r_value_Conscientiousness_conv_max));

%% Shuffle data to obtain permutation statistics:

% obtain shuffled r and p values to enable tests of significance:
tic;
for shuffles=1:null_shuffles
    wave_strength_3D_shuffles=wave_strength_3D_alpha_only(randperm(size(wave_strength_3D_alpha_only,1)),:,:,:);
    for x=1:size(wave_strength_3D_shuffles,2)
        for y=1:size(wave_strength_3D_shuffles,3)
            for z=1:size(wave_strength_3D_shuffles,4)
                [rho,pval] = corr(wave_strength_3D_shuffles(:,x,y,z),personality_trait_table.Agreeableness,'Type','Spearman');
                r_value_Agreeableness_shuffles(shuffles,x,y,z)=rho;
                p_value_Agreeableness_shuffles(shuffles,x,y,z)=pval;

                [rho,pval] = corr(wave_strength_3D_shuffles(:,x,y,z),personality_trait_table.OpenIntellect,'Type','Spearman');
                r_value_OpenIntel_shuffles(shuffles,x,y,z)=rho;
                p_value_OpenIntel_shuffles(shuffles,x,y,z)=pval;

                [rho,pval] = corr(wave_strength_3D_shuffles(:,x,y,z),personality_trait_table.Neuroticism,'Type','Spearman');
                r_value_Neuroticism_shuffles(shuffles,x,y,z)=rho;
                p_value_Neuroticism_shuffles(shuffles,x,y,z)=pval;

                [rho,pval] = corr(wave_strength_3D_shuffles(:,x,y,z),personality_trait_table.Extraversion,'Type','Spearman');
                r_value_Extraversion_shuffles(shuffles,x,y,z)=rho;
                p_value_Extraversion_shuffles(shuffles,x,y,z)=pval;

                [rho,pval] = corr(wave_strength_3D_shuffles(:,x,y,z),personality_trait_table.Conscientiousness,'Type','Spearman');
                r_value_Conscientiousness_shuffles(shuffles,x,y,z)=rho;
                p_value_Conscientiousness_shuffles(shuffles,x,y,z)=pval;
            end
        end
    end
    if mod(shuffles, 100) == 0
        disp(['Step 1 Shuffles completed:' num2str(shuffles)]);
        toc;
    end
end
r_value_Agreeableness_shuffles(p_value_Agreeableness_shuffles>0.05)=0;
r_value_OpenIntel_shuffles(p_value_OpenIntel_shuffles>0.05)=0;
r_value_Neuroticism_shuffles(p_value_Neuroticism_shuffles>0.05)=0;
r_value_Extraversion_shuffles(p_value_Extraversion_shuffles>0.05)=0;
r_value_Conscientiousness_shuffles(p_value_Conscientiousness_shuffles>0.05)=0;

%% ELIMINATE CLUSTERS THAT DID NOT PASS OUR REQUIREMENTS:
Shuffles.r_value_Agreeableness=zeros(5000,7,5,6);
Shuffles.r_value_OpenIntel=zeros(5000,7,5,6);
Shuffles.r_value_Neuroticism=zeros(5000,7,5,6);
Shuffles.r_value_Extraversion=zeros(5000,7,5,6);
Shuffles.r_value_Conscientiousness=zeros(5000,7,5,6);
for shuffles=1:null_shuffles
    % replace clusters that are smaller than 3 or don't contain neighbouring
    % spatial or frequency cells with 0 for all cells in the cluster:
    Clusters_to_remove=[];
    CC = bwconncomp(squeeze(p_value_Neuroticism_shuffles(shuffles,:,:,:)<0.05),6); % convert 3D matrix into binary
    Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
    Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
    for c=1:size(Clusters,1)
        UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
        UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
        UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
        % if the cluster doesn't contain neighbouring spatial or frequency
        % cells, eliminate from the list:
        if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
            Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
        end
    end
    if size(Clusters_to_remove,1)>0
        Clusters(Clusters_to_remove,:)=[];
    end
    % obtain new list of only r-values found within a sig cluster:
    Shuffles.r_value_Neuroticism(shuffles,:,:,:)=zeros(7,5,6);
    for c=1:size(Clusters,1)
        for i=1:size(Clusters.VoxelList{c,1},1)
            index1=Clusters.VoxelList{c,1} (i,1);  
            index2=Clusters.VoxelList{c,1} (i,2);  
            index3=Clusters.VoxelList{c,1} (i,3);  
            Shuffles.r_value_Neuroticism(shuffles,index2,index1,index3)=r_value_Neuroticism_shuffles(shuffles,index2,index1,index3);  
        end
    end
    % replace clusters that are smaller than 3 or don't contain neighbouring
    % spatial or frequency cells with 0 for all cells in the cluster:
    Clusters_to_remove=[];
    CC = bwconncomp(squeeze(p_value_Agreeableness_shuffles(shuffles,:,:,:)<0.05),6); % convert 3D matrix into binary
    Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
    Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
    for c=1:size(Clusters,1)
        UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
        UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
        UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
        % if the cluster doesn't contain neighbouring spatial or frequency
        % cells, eliminate from the list:
        if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
            Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
        end
    end
    if size(Clusters_to_remove,1)>0
        Clusters(Clusters_to_remove,:)=[];
    end
    % obtain new list of only r-values found within a sig cluster:
    for c=1:size(Clusters,1)
        for i=1:size(Clusters.VoxelList{c,1},1)
            index1=Clusters.VoxelList{c,1} (i,1);  
            index2=Clusters.VoxelList{c,1} (i,2);  
            index3=Clusters.VoxelList{c,1} (i,3);  
            Shuffles.r_value_Agreeableness(shuffles,index2,index1,index3)=r_value_Agreeableness_shuffles(shuffles,index2,index1,index3);  
        end
    end
    % replace clusters that are smaller than 3 or don't contain neighbouring
    % spatial or frequency cells with 0 for all cells in the cluster:
    Clusters_to_remove=[];
    CC = bwconncomp(squeeze(p_value_OpenIntel_shuffles(shuffles,:,:,:)<0.05),6); % convert 3D matrix into binary
    Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
    Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
    for c=1:size(Clusters,1)
        UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
        UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
        UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
        % if the cluster doesn't contain neighbouring spatial or frequency
        % cells, eliminate from the list:
        if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
            Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
        end
    end
    if size(Clusters_to_remove,1)>0
        Clusters(Clusters_to_remove,:)=[];
    end
    % obtain new list of only r-values found within a sig cluster:
    for c=1:size(Clusters,1)
        for i=1:size(Clusters.VoxelList{c,1},1)
            index1=Clusters.VoxelList{c,1} (i,1);  
            index2=Clusters.VoxelList{c,1} (i,2);  
            index3=Clusters.VoxelList{c,1} (i,3);  
            Shuffles.r_value_OpenIntel(shuffles,index2,index1,index3)=r_value_OpenIntel_shuffles(shuffles,index2,index1,index3);  
        end
    end
    % replace clusters that are smaller than 3 or don't contain neighbouring
    % spatial or frequency cells with 0 for all cells in the cluster:
    Clusters_to_remove=[];
    CC = bwconncomp(squeeze(p_value_Extraversion_shuffles(shuffles,:,:,:)<0.05),6); % convert 3D matrix into binary
    Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
    Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
    for c=1:size(Clusters,1)
        UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
        UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
        UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
        % if the cluster doesn't contain neighbouring spatial or frequency
        % cells, eliminate from the list:
        if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
            Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
        end
    end
    if size(Clusters_to_remove,1)>0
        Clusters(Clusters_to_remove,:)=[];
    end
    % obtain new list of only r-values found within a sig cluster:
    for c=1:size(Clusters,1)
        for i=1:size(Clusters.VoxelList{c,1},1)
            index1=Clusters.VoxelList{c,1} (i,1);  
            index2=Clusters.VoxelList{c,1} (i,2);  
            index3=Clusters.VoxelList{c,1} (i,3);  
            Shuffles.r_value_Extraversion(shuffles,index2,index1,index3)=r_value_Extraversion_shuffles(shuffles,index2,index1,index3);  
        end
    end
    % replace clusters that are smaller than 3 or don't contain neighbouring
    % spatial or frequency cells with 0 for all cells in the cluster:
    Clusters_to_remove=[];
    CC = bwconncomp(squeeze(p_value_Conscientiousness_shuffles(shuffles,:,:,:)<0.05),6); % convert 3D matrix into binary
    Clusters=regionprops3(CC,"Volume","VoxelList"); % get list of connected cells
    Clusters(Clusters.Volume<=3,:)=[]; % eliminate connected clusters smaller than 3 cells in size
    for c=1:size(Clusters,1)
        UniqueCluster_D1=unique(Clusters.VoxelList{c,1}(:,1));
        UniqueCluster_D2=unique(Clusters.VoxelList{c,1}(:,2));
        UniqueCluster_D3=unique(Clusters.VoxelList{c,1}(:,3));
        % if the cluster doesn't contain neighbouring spatial or frequency
        % cells, eliminate from the list:
        if (size(UniqueCluster_D1,1)<2 && size(UniqueCluster_D2,1)<2) || size(UniqueCluster_D3,1)<2
            Clusters_to_remove(size(Clusters_to_remove,1)+1,1)=c;
        end
    end
    if size(Clusters_to_remove,1)>0
        Clusters(Clusters_to_remove,:)=[];
    end
    % obtain new list of only r-values found within a sig cluster:
    for c=1:size(Clusters,1)
        for i=1:size(Clusters.VoxelList{c,1},1)
            index1=Clusters.VoxelList{c,1} (i,1);  
            index2=Clusters.VoxelList{c,1} (i,2);  
            index3=Clusters.VoxelList{c,1} (i,3);  
            Shuffles.r_value_Conscientiousness(shuffles,index2,index1,index3)=r_value_Conscientiousness_shuffles(shuffles,index2,index1,index3);  
        end
    end
    if mod(shuffles, 100) == 0
        disp(['Step 2 Shuffles completed:' num2str(shuffles)]);
        toc;
    end
end

% obtain maximum neighbour clusters within each cluster map for each of the shuffles:
for rdmsations=1:null_shuffles
    for map=1:8
        shuffle_r_value_Agreeableness_max(rdmsations,map)=max(abs(convn(Shuffles.r_value_Agreeableness(rdmsations,:,:,:),convol_map{map},'same')),[],'all');
        shuffle_r_value_OpenIntel_max(rdmsations,map)=max(abs(convn(Shuffles.r_value_OpenIntel(rdmsations,:,:,:),convol_map{map},'same')),[],'all');
        shuffle_r_value_Neuroticism_max(rdmsations,map)=max(abs(convn(Shuffles.r_value_Neuroticism(rdmsations,:,:,:),convol_map{map},'same')),[],'all');
        shuffle_r_value_Extraversion_max(rdmsations,map)=max(abs(convn(Shuffles.r_value_Extraversion(rdmsations,:,:,:),convol_map{map},'same')),[],'all');
        shuffle_r_value_Conscientiousness_max(rdmsations,map)=max(abs(convn(Shuffles.r_value_Conscientiousness(rdmsations,:,:,:),convol_map{map},'same')),[],'all');
    end
end

% obtain maximum neighbour clusters across neighbour maps:
shuffle_r_value_Agreeableness_max_across_maps=max(shuffle_r_value_Agreeableness_max,[],2);
shuffle_r_value_OpenIntel_max_across_maps=max(shuffle_r_value_OpenIntel_max,[],2);
shuffle_r_value_Neuroticism_max_across_maps=max(shuffle_r_value_Neuroticism_max,[],2);
shuffle_r_value_Extraversion_max_across_maps=max(shuffle_r_value_Extraversion_max,[],2);
shuffle_r_value_Conscientiousness_max_across_maps=max(shuffle_r_value_Conscientiousness_max,[],2);

% perform comparisons against permutation statistics:
cluster_p_vals(1)=sum(shuffle_r_value_Agreeableness_max_across_maps>real_r_value_Agreeableness_conv_max)/null_shuffles;
cluster_p_vals(2)=sum(shuffle_r_value_OpenIntel_max_across_maps>real_r_value_OpenIntel_conv_max)/null_shuffles;
cluster_p_vals(3)=sum(shuffle_r_value_Neuroticism_max_across_maps>real_r_value_Neuroticism_conv_max)/null_shuffles;
cluster_p_vals(4)=sum(shuffle_r_value_Extraversion_max_across_maps>real_r_value_Extraversion_conv_max)/null_shuffles;
cluster_p_vals(5)=sum(shuffle_r_value_Conscientiousness_max_across_maps>real_r_value_Conscientiousness_conv_max)/null_shuffles;

% control for multiple comparisons at the level of personality factor
% across each overall p-value from the cluster statistics:
cluster_p_vals
cluster_statistics_BHfdr_p=mafdr(cluster_p_vals,'BHFDR','true')
disp('Agreeableness, Openness/Intellect, Neuroticism, Extraversion, Conscientiousness');

%% Figures:
% Draw figures of rho values in each spatial dimension for open/intellect
% and agreeableness at 10Hz:
Agreeableness_r_values_rounded=round(stats_3D.r_value_Agreeableness,3);
figure;heatmap(Agreeableness_r_values_rounded(:,:,3));
OpenIntel_r_values_rounded=round(stats_3D.r_value_OpenIntel,3);
figure;heatmap(OpenIntel_r_values_rounded(:,:,3));
