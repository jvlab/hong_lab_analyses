% hlid_orn_tables_proc_rs: read orn and process responses from several panels
%
% This uses the tables created by Jon Drover, in which responses to one or
% more panel and diagnostic odors have been affine-adjusted
%
% eventually, to create coordinate sets, do various kinds of merge, to compare with kenyon cell datasets and compare with behavior
%
%   See also:  HLID_SETUP, HLID_ORN_TABLES_READ, RS_IMPORT_COORDSETS, RS_CONCAT_COORDSETS, PSG_PCAOFFSET.
%
hlid_setup;
%
if ~exist('dim_max_pca') dim_max_pca=16; end
%
if ~exist('path_orn_tables') path_orn_tables='.\data\orn_tables\'; end
%
if ~exist('path_beh') path_beh='C:\Users\jdvicto\OneDrive - Weill Cornell Medicine\CloudStorage\From_HongLab\HongLabOrig_for_jdv\volumetric_KC'; end
if ~exist('filename_beh') filename_beh='attractiveness_per_fly_overview.xlsx'; end
%
if ~exist('opts_orn_read')
    opts_orn_read=struct;
end
opts_orn_read=filldefault(opts_orn_read,'path_orn_tables',path_orn_tables);
opts_orn_read=filldefault(opts_orn_read,'origin_select_all',1);
opts_orn_read=filldefault(opts_orn_read,'origin_keep_label',0);
opts_orn_read=filldefault(opts_orn_read,'conc_select_all',[]);
opts_orn_read=filldefault(opts_orn_read,'conc_keep_label',[]);
%
[t_combined,t_byorigin,t_read,opts_orn_read_used]=hlid_orn_tables_read(opts_orn_read);
data_col_ptr=strmatch(opts_orn_read_used.last_meta_column,t_combined.Properties.VariableNames,'exact');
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
%pca
opts_import_pca=opts_import;
opts_import_pca.label=cat(2,'pca: ',opts_import.label);
opts_import_pca.label_long=cat(2,'pca: ',opts_import.label_long);
offset_pca=zeros(1,size(coords,2));
opts_pca=struct;
opts_pca.nd_max=min(dim_max_pca,size(coords,2));
[coords_pca,recon_coords,var_ex,var_tot,coord_maxdiff,opts_pca_used]=psg_pcaoffset(coords,offset_pca,opts_pca);
[data_combined_pca,aux_out_import_combined_pca]=rs_import_coordsets(coords_pca,setfield(struct(),'opts_import',opts_import_pca));
%
opts_disp=struct;
opts_disp.data_label_interpreter='none';
opts_disp.set_labels=data_combined_pca.sets{1}.label;
aux_disp_out=rs_disp_coordsets(data_combined_pca,setfield(struct(),'opts_disp',opts_disp));
%
%import by_origin datasets
%
n_origins=length(t_byorigin);
opts_check=setfield(struct(),'if_warn',0);
for k=1:n_origins
    coords=table2array(t_byorigin{k}(:,data_col_ptr+1:end));
    opts_import=struct;
    opts_import.typenames=cellstr(table2array(t_byorigin{k}(:,'odor')));
    label_base=sprintf('conc: %s; av: %1.0f, %s',opts_orn_read_used.conc_string,1-opts_orn_read_used.conc_keep_label,opts_orn_read_used.panel_diag_string);
    opts_import.label=cat(2,label_base,sprintf(' origin: %s',opts_orn_read_used.origin_select_list{k})); %label for combined
    opts_import.label_long=cat(2,opts_import.label,sprintf(' %s',opts_orn_read_used.file_string));
    [data,aux_out_import_combined]=rs_import_coordsets(coords,setfield(struct(),'opts_import',opts_import));
    if k==1
        data_byorigin=data;
    else
        data_byorigin=rs_concat_coordsets(data_byorigin,data,setfield(struct(),'opts_check',opts_check));
    end
end
[data_byorigin_aligned,aux_out]=rs_align_coordsets(data_byorigin,setfield(struct(),'opts_check',opts_check));
%concatenate, plot, pca, align, plot
%
%
%
%read behavioral data
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
table_beh=readtable(cat(2,path_beh,filesep,filename_beh));
warning('on', 'MATLAB:table:ModifiedAndSavedVarnames');
disp(sprintf('behavioral data read from %s',filename_beh));

% typenames_beh=table_beh.Properties.VariableDescriptions(2:end)'; %skip the index column
% nstims_beh=length(typenames_beh);
% rownames_beh=table_beh.fly;
% rownums_beh=strmatch('202',rownames_beh); %fly names are 2024_*, etc
% %
% data_beh=table2array(table_beh(rownums_beh,2:end))'; %rows are stimuli, cols are preps
% nstims_beh=size(data_beh,1);
% npreps_beh=size(data_beh,2);
% disp(sprintf('behavioral data read for %2.0f stimuli from %2.0f preps',nstims_beh,npreps_beh));
% %
% if ~exist('tol') tol=10^-5; end %for matching stat calcs with matlab
% if ~exist('dmax') dmax=5; end
% if ~exist('dims_plot') dims_plot=[2 3];end
% if ~exist('line_width') line_width=2; end
% if ~exist('marker_size') marker_size=12; end
% if ~exist('marker_size_nobeh') marker_size_nobeh=8; end
% %
% dmax=getinp('maximum dimension to analyze','d',[2 10],dmax);
% dims_plot=getinp('dimensions to plot (0 for none)','d',[0 dmax],dims_plot);
% dims_plot=setdiff(dims_plot,[0 1]);
% if ~isempty(dims_plot)
%     if_plain=getinp('1 to also plot spaces without color-by-behavior','d',[0 1],0);
% end
% %
% if ~exist('opts_read') opts_read=struct(); end
% opts_read.input_type=1; %just data
% opts_read.if_warn=0; %may have different sets of stimuli or stimuli in different orders
% opts_read.if_auto=1; %no confirmation needed
% opts_read.type_class_def='hlid';
% opts_read.type_coords_def='zeros';
% opts_read.type_class_aux=opts_read.type_class_def;
% opts_read.ui_filter='*coords*consensus*sf0*dff*pr-all*';
% opts_read.if_log=0;
% %
% if ~exist('opts_check') opts_check=struct(); end
% opts_check.if_warn=0;
% %
% if ~exist('opts_disp') opts_disp=struct(); end
% opts_disp.coord_group_method='keeplow';
% opts_disp.if_legend=0;
% opts_disp.callout_amount=0.5;
% opts_disp.set_markersizes=marker_size;
% opts_disp.set_colors='k';
% %
% aux=struct;
% aux.nsets=0;
% aux.opts_check=opts_check;
% aux.opts_read=opts_read;
% %
% fullnames=[];
% [data_read,aux_read_out]=rs_get_coordsets(fullnames,aux);
% nsets=length(data_read.sets);
% disp(sprintf(' %3.0f sets read.',nsets));
% %
% beh_string=filename_beh;
% %
% %calculate and plot
% hlid_vi_coords_behav_do;
