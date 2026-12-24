% hlid_orn_tables_proc_rs: read orn and process responses from several panels
%
% This uses the tables created by Jon Drover, in which responses to one or more panel and diagnostic odors have been affine-adjusted
%
% to do:
% 
%  * to compare with kenyon cell datasets and compare with behavior
%  * bring out stats of pca
%
%   See also:  HLID_SETUP, HLID_ORN_TABLES_READ, RS_IMPORT_COORDSETS, RS_CONCAT_COORDSETS, RS_DISP_COORDSETS, 
%     RS_ALIGN_COORDSETS, RS_KNIT_COORDSETS, OVERLAP_HEURISTICS,
%     PSG_PCAOFFSET, HLID_VI_COORDS_BEHAV_RS.
%
hlid_setup;
%
if ~exist('dim_max_pca') dim_max_pca=16; end
if ~exist('dim_max_knit') dim_max_knit=7; end
if ~exist('nshuffs') nshuffs=100; end
%
if ~exist('set_colors') set_colors={'k',[0.5 0 0.5],'r',[.1 .6 0],'c'}; end
if ~exist('coord_groups') coord_groups=[1 2 3;1 4 5;2 3 4; 3 4 5]; end
if ~exist('dim_select') dim_select=max(coord_groups(:)); end
if ~exist('coord_group_size') coord_group_size=size(coord_groups,2); end
if ~exist('fig_position') fig_position=[50 100 1500 1000]; end
if ~exist('if_skewpos') if_skewpos=1; end
%
if ~exist('path_orn_tables') path_orn_tables='.\data\orn_tables\'; end
if ~exist('path_beh') path_beh='C:\Users\jdvicto\OneDrive - Weill Cornell Medicine\CloudStorage\From_HongLab\HongLabOrig_for_jdv\volumetric_KC'; end
if ~exist('filename_beh') filename_beh='attractiveness_per_fly_overview.xlsx'; end
%
opts_check=setfield(struct(),'if_warn',0);
aux_nocheck=setfield(struct(),'opts_check',opts_check);
%
if ~exist('opts_orn_read')
    opts_orn_read=struct;
end
scenarios=cell(0);
scenarios{1}.desc='average across origins, use ORN identity, pca, high concentration only';
scenarios{2}.desc='average across origins, use ORN identity, pca, all concentrations, keep concentrations separate';
scenarios{3}.desc='average across origins, use ORN identity, pca, all concentrations, average across concentrations';
%
scenarios{1}.opts=opts_orn_read;
%
scenarios{1}.opts.path_orn_tables=path_orn_tables;
scenarios{1}.opts.origin_select_all=1;
scenarios{1}.opts.origin_keep_label=0;
scenarios{1}.opts.conc_select_all=0;
scenarios{1}.opts.conc_keep_label=0;
scenarios{1}.opts.panel_diag_select=[];
%
scenarios{2}.opts=scenarios{1}.opts;
scenarios{2}.opts.conc_select_all=1;
scenarios{2}.opts.conc_keep_label=1;
%
scenarios{3}.opts=scenarios{1}.opts;
scenarios{3}.opts.conc_select_all=1;
scenarios{3}.opts.conc_keep_label=0;
%
n_scenarios=length(scenarios);
for k=1:n_scenarios
    disp(sprintf(' %1.0f->%s',k,scenarios{k}.desc));
end
sc=0;
while (sc==0)
    sc=getinp('choice (negative to choose origins)','d',[-n_scenarios n_scenarios]);
end
opts_orn_read=scenarios{abs(sc)}.opts;
if sc<0
    opts_orn_read.origin_select_all=0;
    opts_orn_read.origin_select_list=[];
end
%
[t_combined,t_byorigin,t_read,opts_orn_read_used]=hlid_orn_tables_read(opts_orn_read);
data_col_ptr=strmatch(opts_orn_read_used.last_meta_column,t_combined.Properties.VariableNames,'exact');
orn_labels=t_combined.Properties.VariableNames(data_col_ptr+1:end);
n_orn=length(orn_labels);
%
%import combined dataset
% 
coords=table2array(t_combined(:,data_col_ptr+1:end));
opts_import=struct;
opts_import.typenames=cellstr(table2array(t_combined(:,'odor')));
label_base=sprintf('conc: %s; av: %1.0f, %s',opts_orn_read_used.conc_string,1-opts_orn_read_used.conc_keep_label,opts_orn_read_used.panel_diag_string);
opts_import.label=cat(2,label_base,sprintf(' origin: %s; av: %1.0f',opts_orn_read_used.origin_select_string,1-opts_orn_read_used.origin_keep_label)); %label for combined
opts_import.label_long=cat(2,opts_import.label,sprintf(' %s',opts_orn_read_used.file_string));
[data_combined,aux_out_import_combined]=rs_import_coordsets(coords,setfield(struct(),'opts_import',opts_import));
%pca rotation for combined dataset
opts_import_pca=opts_import;
opts_import_pca.label=cat(2,'pca: ',opts_import.label);
opts_import_pca.label_long=cat(2,'pca: ',opts_import.label_long);
offset_pca=zeros(1,size(coords,2));
opts_pca=struct;
opts_pca.nd_max=min(dim_max_pca,size(coords,2));
opts_pca.if_skewpos=if_skewpos;
[coords_pca,recon_coords,var_ex,var_tot,coord_maxdiff,opts_pca_used]=psg_pcaoffset(coords,offset_pca,opts_pca); %do PCA
orth_pca=opts_pca_used.qv;
coords_pca_check=repmat(offset_pca,size(coords,1),1)+(coords-repmat(offset_pca,size(coords,1),1))*orth_pca; %verify PCA
disp(sprintf('check for pca rotation: %12.8f',max(abs(coords_pca_check(:)-coords_pca(:)))));
[data_combined_pca,aux_out_import_combined_pca]=rs_import_coordsets(coords_pca,setfield(struct(),'opts_import',opts_import_pca));
%
%plot pc weights
%
figure;
set(gcf,'Position',[50 100 1200 800]);
set(gcf,'NumberTitle','off');
set(gcf,'Name',cat(2,'pc weights: ',opts_import.label));
imagesc(orth_pca(:,[1:dim_max_pca]),max(abs(orth_pca(:)))*[-1 1]);
xlabel('pc');
set(gca,'XTick',[1:dim_max_pca]);
ylabel('orn');
set(gca,'YTick',[1:n_orn]);
set(gca,'YTickLabel',orn_labels);
colorbar;
%
axes('Position',[0.01,0.01,0.01,0.01]); %for text
text(0,0,get(gcf,'Name'));
axis off;
axes('Position',[0.01,0.04,0.01,0.01]); %for text
text(0,0,scenarios{abs(sc)}.desc);
axis off;
%
%basic plot of combined space
%
disp('plotting combined space in its principal components');
opts_disp=struct;
opts_disp.data_label_interpreter='none';
opts_disp.set_labels=data_combined_pca.sets{1}.label;
opts_disp.dim_select=dim_select;
opts_disp.coord_group_size=coord_group_size;
opts_disp.coord_group_method='list';
opts_disp.coord_groups=coord_groups;
opts_disp.axis_label_prefix='pc';
opts_disp.fig_name=data_combined_pca.sets{1}.label;
opts_disp.fig_position=fig_position;
aux_disp_out=rs_disp_coordsets(data_combined_pca,setfield(struct(),'opts_disp',opts_disp));
%
axes('Position',[0.01,0.01,0.01,0.01]); %for text
text(0,0,get(gcf,'Name'),'Interpreter','none');
axis off;
axes('Position',[0.01,0.04,0.01,0.01]); %for text
text(0,0,scenarios{abs(sc)}.desc);
axis off;
%
%determine if there are data points that differ only in concentration, and if so, plot with these connected
%
typenames_orig=data_combined_pca.sas{1}.typenames;
n_stims=length(typenames_orig);
odor_names=cell(n_stims,1);
conc_strings=cell(n_stims,1);
conc_firstvals=NaN(n_stims,1);
for k=1:n_stims
    cptr=min(find(typenames_orig{k}==opts_orn_read_used.conc_separator));
    if isempty(cptr)
        odor_names{k}=typenames_orig{k};
    else
        odor_names{k}=typenames_orig{k}(1:cptr-1);
        conc_strings{k}=typenames_orig{k}(cptr+1:end);
        cv=str2num(conc_strings{k});
        if length(cv)>0
            conc_firstvals(k)=cv(1);
        end
    end
end
connect_ptrs=zeros(0,2);
odor_names_unique=unique(odor_names);
data_label_override=typenames_orig;
if length(odor_names_unique)<n_stims
    for k=1:length(odor_names_unique)
        matches=strmatch(odor_names_unique{k},odor_names,'exact');
        if length(matches)>1
            [cv_sort,idx]=sort(conc_firstvals(matches));
            matches=matches(idx); % sort matches in order of concentration
            connect_ptrs=[connect_ptrs;[matches(1:end-1) matches(2:end)]];
            data_label_override(matches(1:end-1))=conc_strings(matches(1:end-1));
        end
    end
end
if ~isempty(connect_ptrs)
    opts_disp2=opts_disp;
    opts_disp2.fig_name=cat(2,opts_disp.fig_name,' concs connected');
    opts_disp2.data_label_override=data_label_override;
    opts_disp2.connect_data_method='list';
    opts_disp2.connect_data_list=connect_ptrs;
    aux_disp_out2=rs_disp_coordsets(data_combined_pca,setfield(struct(),'opts_disp',opts_disp2));
    %
    axes('Position',[0.01,0.01,0.01,0.01]); %for text
    text(0,0,get(gcf,'Name'),'Interpreter','none');
    axis off;
    axes('Position',[0.01,0.04,0.01,0.01]); %for text
    text(0,0,scenarios{abs(sc)}.desc);
    axis off;
end
%
%import byorigin datasets, and project into pca space from combined dataset
%
n_origins=length(t_byorigin);
coords_byorigin=cell(1,n_origins);
coords_byorigin_pca=cell(1,n_origins);
for k=1:n_origins
    coords_byorigin{k}=table2array(t_byorigin{k}(:,data_col_ptr+1:end));
    coords_byorigin_pca{k}=repmat(offset_pca,size(coords_byorigin{k},1),1)+(coords_byorigin{k}-repmat(offset_pca,size(coords_byorigin{k},1),1))*orth_pca;
    opts_import=struct;
    opts_import.typenames=cellstr(table2array(t_byorigin{k}(:,'odor')));
    label_base=sprintf('conc: %s; av: %1.0f, %s',opts_orn_read_used.conc_string,1-opts_orn_read_used.conc_keep_label,opts_orn_read_used.panel_diag_string);
    opts_import.label=cat(2,label_base,sprintf(' origin: %s',opts_orn_read_used.origin_select_list{k})); %label for combined
    opts_import.label_long=cat(2,opts_import.label,sprintf(' %s',opts_orn_read_used.file_string));
    data=rs_import_coordsets(coords_byorigin{k},setfield(struct(),'opts_import',opts_import));
    opts_import_pca.label=cat(2,'pca: ',opts_import.label);
    opts_import_pca.label_long=cat(2,'pca: ',opts_import.label_long);
    data_pca=rs_import_coordsets(coords_byorigin_pca{k},setfield(struct(),'opts_import',opts_import));
    if k==1
        data_byorigin=data;
        data_byorigin_pca=data_pca;
    else
        data_byorigin=rs_concat_coordsets(data_byorigin,data,aux_nocheck);
        data_byorigin_pca=rs_concat_coordsets(data_byorigin_pca,data_pca,aux_nocheck);
    end
end
[data_byorigin_aligned,aux_out_aligned]=rs_align_coordsets(data_byorigin,aux_nocheck);
[data_byorigin_pca_aligned,aux_out_pca_aligned]=rs_align_coordsets(data_byorigin_pca,aux_nocheck);
%
%plot byorigin, and connect points from same datasets
%
disp('plotting by-origin spaces in the principal components of the combined space');
opts_disp_byorigin=opts_disp;
opts_disp_byorigin.fig_name=sprintf('%s conc:%s %s',opts_orn_read_used.file_string,opts_orn_read_used.conc_string,opts_orn_read_used.panel_diag_string);
opts_disp_byorigin.set_labels=opts_orn_read_used.origin_select_list;
opts_disp_byorigin.set_colors=set_colors;
opts_disp_byorigin.data_label_setsel_method='all'; 
opts_disp_byorigin.connect_sets_method='all'; 
%opts_disp_byorigin.data_label_override=data_label_override; %do not
%override labels; need full labels since odorants with different concentrations may be in different datasets, and therefore not connected
opts_disp_byorigin.connect_data_method='list';
opts_disp.byorigin.connect_data_list=connect_ptrs;
aux_disp_byorigin_out=rs_disp_coordsets(data_byorigin_pca_aligned,setfield(struct(),'opts_disp',opts_disp_byorigin));
%
axes('Position',[0.01,0.01,0.01,0.01]); %for text
text(0,0,get(gcf,'Name'),'Interpreter','none');
axis off;
axes('Position',[0.01,0.04,0.01,0.01]); %for text
text(0,0,scenarios{abs(sc)}.desc);
axis off;
%
%knit based on individual pcas if there are sufficient overlaps
%
overlaps=aux_out_aligned.ovlp_array;
disp('data table');
disp(overlaps'*overlaps);
h=overlap_heuristics(overlaps);
disp(sprintf('dimension limit estimated at %3.0f (limit due to un-duplicated stimuli: %3.0f, limit due to number of overlapping distances: %3.0f)',...
    h.dmax,h.dmax_free,h.dmax_constraints));
dim_max_knit_use=getinp('maximum dimension to knit (0 to skip)','d',[0 dim_max_knit],max(0,min(h.dmax,dim_max_knit)));    
if dim_max_knit_use>0
    disp('knitting by-origin pca spaces');
    opts_knit=struct;
    opts_knit.allow_scale=0;
    opts_knit.allow_offset=1;
    opts_knit.if_stats=1;
    opts_knit.nshuffs=nshuffs;
    opts_knit.dim_max_in=dim_max_knit_use;
    [data_byorigin_pca_knit,aux_knit_out]=rs_knit_coordsets(data_byorigin_pca_aligned,setfield(aux_nocheck,'opts_knit',opts_knit));
    %
    %plot in its space
    %
    disp('plotting knitted space in its principal components');
    opts_disp_knit=opts_disp;
    opts_disp_knit.fig_name=cat(2,opts_disp.fig_name,' from ORN-agnoistic knitting');
    aux_disp_knit_out=rs_disp_coordsets(data_byorigin_pca_knit,setfield(struct(),'opts_disp',opts_disp_knit));
    %
    axes('Position',[0.01,0.01,0.01,0.01]); %for text
    text(0,0,get(gcf,'Name'),'Interpreter','none');
    axis off;
    axes('Position',[0.01,0.04,0.01,0.01]); %for text
    text(0,0,scenarios{abs(sc)}.desc);
    axis off;
end
%
%if knitting is done in enough dimensions as orn alignment, then compare these spaces and plot
%
if dim_max_knit_use>=max(coord_groups(:))
    disp('aligning space from ORN registration with space from knitted pcs byorigin')
    data_compare=rs_align_coordsets(rs_concat_coordsets(data_combined_pca,data_byorigin_pca_knit),aux_nocheck);
    opts_knit_compare=struct;
    opts_knit_compare_allow_scale=0;
    opts_knit_compare.allow_offset=1;
    opts_knit_compare.if_stats=1;
    opts_knit_compare.if_plot=1;
    opts_knit_compare.nshuffs=nshuffs;
    opts_knit_compare.dim_max_in=dim_max_knit_use;
    [data_compare_knit,aux_compare_knit]=rs_knit_coordsets(data_compare,setfield(aux_nocheck,'opts_knit',opts_knit_compare));
    %
    opts_disp_compare=opts_disp;
    opts_disp_compare.set_labels={'merge by ORN','merge by knitting'};
    opts_disp_compare.set_colors={'k','r'};
    opts_disp_compare.fig_name=cat(2,data_combined_pca.sets{1}.label,' alignment methods');
    opts_disp_compare.connect_sets_method='all';
    %
    data_compare=aux_compare_knit.components;
    aux_disp_compare_out=rs_disp_coordsets(data_compare,setfield(struct(),'opts_disp',opts_disp_compare));
    %
    axes('Position',[0.01,0.01,0.01,0.01]); %for text
    text(0,0,get(gcf,'Name'),'Interpreter','none');
    axis off;
    axes('Position',[0.01,0.04,0.01,0.01]); %for text
    text(0,0,scenarios{abs(sc)}.desc);
    axis off;
    %calculate Procrustes stats
    dprocrustes=zeros(1,dim_max_knit_use);
    for k=1:dim_max_knit_use
        dprocrustes(k)=procrustes(data_compare.ds{2}{k},data_compare.ds{1}{k},'Scaling',false);
        disp(sprintf(' dim %3.0f: Procrustes d (merge by ORN -> merge by knitting:  %7.5f',k,dprocrustes(k)));
    end
end
%
%read behavioral data
%
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
table_beh=readtable(cat(2,path_beh,filesep,filename_beh));
warning('on', 'MATLAB:table:ModifiedAndSavedVarnames');
disp(sprintf('behavioral data read from %s',filename_beh));
% see hlid_vi_coords_behav_rs
