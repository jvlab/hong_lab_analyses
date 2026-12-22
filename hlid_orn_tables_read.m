function [t_combined,t_byorigin,t_read,opts_used]=hlid_orn_tables_read(opts)
%   [t_combined,t_byorigin,t_read,opts_used]=hlid_orn_tables_read(opts)=hlid_orn_tables_read(opts) reads and selects ORN data from tables created by Jon Drover
% 
% file names may be passed or will be requested if opts field is present but empty
% in t_combined and t_byorigin, stimuli that are considered identical (based on the stimulus label, which, optionally, includes origin and concentration) are averaged
% conc, origin, and diagF columns are updated to cell arrays to reflect the components of the average
%
%  opts: options, can be omitted
%     files: cell array of file names; if omitted or blank, requested from gui
%     path_orn_tables: default path to table data
%     name_filter: name filter for ui getfile
%     table_name: name of variable in each file that contains the data file, defaults to 'T'
%     origin_select_all: 1 to select all (default), 0 to use origin_select_list
%     origin_select_list: string or cell array of strings of origins to select (requested if empty)
%     origin_keep_label: 1 to keep origin label stim label in combined, (default), 0 to omit (requested if empty), 2 to keep in combined and byorigin
%     origin_separator: separator for origin text string, defaults to '_'
%     panel_diag_select: 1 for panel, 2 for diagnostics, 3 for both (default: 1)
%     conc_select_all: 1 to use all concentrations, 0 to just use highest, -1 to just use lowest; default is 1
%     conc_keep_label: 1 to keep concentration label with stim label, 0 to omit, default is max(conc_select_all,0)
%     conc_separator: separator for concentration string, defaults to '@'
%     last_meta_column: column header for last metadata column, defaults to 'diagF'
%   
%  t_combined: combined tables, after selection by origin, concentration, etc.
%  t_byorigin: cell array, t_combined, one for each origin
%  t_read: the raw tables as read, unselected
%  opts_used:options used, along with convenient labeling strings
%
%   See also:  HLID_ORN_TABLES_PROC_RS.
%
if nargin==0
    opts=struct;
end
opts=filldefault(opts,'path_orn_tables','.\data\orn_tables\');
opts=filldefault(opts,'name_filter','*table*.mat');
opts=filldefault(opts,'table_name','T'); %name of table
opts=filldefault(opts,'files',cell(0));
opts=filldefault(opts,'origin_select_all',1);
opts=filldefault(opts,'origin_select_list',cell(0));
opts=filldefault(opts,'origin_keep_label',1);
opts=filldefault(opts,'origin_separator','_');
opts=filldefault(opts,'panel_diag_select',1);
opts=filldefault(opts,'conc_select_all',1);
opts=filldefault(opts,'conc_keep_label',1);
opts=filldefault(opts,'conc_separator','@');
opts=filldefault(opts,'last_meta_column','diagF');
%
panel_diag_strings={'panel','diag','panel+diag'};
conc_strings={'low','high','all'};
%
data=struct;
%read and concatenate tables
if length(opts.files)==0
    [filenames,pathname]=uigetfile(cat(2,opts.path_orn_tables,filesep,opts.name_filter),'Choose one or more tables with ORN data in tables',[],'MultiSelect','on');
    opts.path_orn_tables=pathname;
    opts.files=filenames;
end
if ~iscell(opts.files)
    opts.files={opts.files};
end
n_files=length(opts.files);
k_read=0;
t_read=cell(1,n_files);
t_combined=[];
t_byorigin=[];
t_concat=[];
opts.file_string=[];
for k=1:n_files
    opts.file_string=cat(2,opts.file_string,opts.files{k});
    if k<n_files
        opts.file_string=cat(2,opts.file_string,'+');
    end
    fullname=(cat(2,opts.path_orn_tables,filesep,opts.files{k}));
    fullname=strrep(cat(2,fullname,'.mat'),'.mat.mat','.mat');
    if exist(fullname,'file')
        m=load(fullname);
        if isfield(m,opts.table_name)
            T=m.(opts.table_name);
            if istable(T)
                k_read=k_read+1;
                t_read{k}=T;
                if k_read==1
                    t_concat=T;
                else
                    t_concat=[t_concat;T];
                end
                disp(sprintf('table %2.0f: %20s read from file %s',k,opts.table_name,fullname));
            else
                disp(sprintf(' no table %s found in %s',opts.table_name,fullname));
            end
        else
            disp(sprintf(' no variable %s found in %s',opts.table_name,fullname));
        end
    else
        disp(sprintf('%s not found',fullname))
    end
end
if ~isempty(t_concat)
    %
    %select based on origin
    %
    origin_list=cellstr(table2array(unique(t_concat(:,'origin'))));
    odorant_list=cellstr(table2array(unique(t_concat(:,'odor'))));
    n_origins=length(origin_list);
    n_odorants=length(odorant_list);
    disp(sprintf('concatenated orn data table from %2.0f files:',k_read));
    disp(sprintf('before selection: %2.0f entries, %2.0f origins, %3.0f unique odor labels',...
        size(t_concat,1),n_origins,n_odorants));
    disp('origin list');
    disp(origin_list);
    %
    if opts.origin_select_all
        opts.origin_select_list=origin_list;
    end
    if isempty(opts.origin_select_list) %select by dialog
        for k=1:length(origin_list)
            disp(sprintf('%1.0f->%s',k,origin_list{k}));
        end
        origin_ptrs=getinp('choice(s)','d',[1 length(origin_list)],[1:length(origin_list)]);
        opts.origin_select_list=origin_list(origin_ptrs);
    else
        if ~iscell(opts.origin_select_list)
            opts.origin_select_list={opts.origin_select_list};
        end
    end
    n_origins=length(opts.origin_select_list);
    opts.origin_select_string=[];
    for k=1:n_origins
        opts.origin_select_string=cat(2,opts.origin_select_string,opts.origin_select_list{k});
        if k<n_origins
            opts.origin_select_string=cat(2,opts.origin_select_string,'+');
        end
    end
    %
    if isempty(opts.origin_keep_label)
        opts.origin_keep_label=getinp('1 to keep origin label in stim label in combined file, 0 to omit, 2 to keep in byorigin-tables as well','d',[0 2],double(length(origin_list)>1));
    end
    if isempty(opts.conc_select_all)
        opts.conc_select_all=getinp('1 to use all concentrations, 0 to just use highest, -1 to just use lowest','d',[-1 1],1);
    end
    if isempty(opts.conc_keep_label)
        opts.conc_keep_label=getinp('1 to keep concentration label in stim label, 0 to omit (1 will prevent averaging across concentrations)','d',[0 1],max(opts.conc_select_all,0));
    end
    opts.conc_string=conc_strings{opts.conc_select_all+2};
    %
    %select based on panel or diagnostic
    %
    if isempty(opts.panel_diag_select)
        for k=1:length(panel_diag_strings)
            disp(sprintf('%1.0f->%s',k,panel_diag_strings{k}));
        end
        opts.panel_diag_select=getinp('choice','d',[1 length(panel_diag_strings)],1);
    end
    opts.panel_diag_string=panel_diag_strings{opts.panel_diag_select};
    t_panel=t_concat(t_concat.diagF=='panel',:);
    t_diag=t_concat(t_concat.diagF=='diagnostic',:);
    switch opts.panel_diag_string
        case 'panel'
            t_pd=t_panel;
        case 'diag'
            t_pd=t_diag;
        case 'panel+diag'
            t_pd=[t_panel;t_diag];
    end
    t_origin=[];
    n_odorants_each=zeros(n_origins);
    t_byorigin=cell(1,n_origins);
    for k=1:n_origins
        origin_select=opts.origin_select_list{k};
        t_origin_allconc=t_pd(t_pd.origin==origin_select,:);
        odorants=cellstr(table2array(unique(t_origin_allconc(:,'odor'))));
        n_odorants_each(k)=length(odorants);
        disp(sprintf(' for origin %6s: %4.0f entries, %3.0f unique odor labels.',origin_select,size(t_origin_allconc,1),n_odorants_each(k)));
        %
        t_origin=[]; %table for this origin
        t_byorigin_nolabel=[]; %table for this origin, but no origin label
        %
        %within each panel, select based on concentration and optionally origin and concentration to label
        %
        for io=1:n_odorants_each(k)
            t_oc=t_origin_allconc(t_origin_allconc.odor==odorants{io},:);
            concs_cell=table2cell(t_oc(:,'conc')); %concentration entry may be a non-singleton
            n_concs=size(concs_cell,1);
            concs_first=zeros(n_concs,1);
            odor_label=cellstr(t_oc{:,'odor'});
            odor_label_noorigin=odor_label;
            for ic=1:n_concs
                u=cellstr(concs_cell{ic});
                v=str2num(u{1});
                if opts.conc_keep_label
                    odor_label{ic}=strrep(cat(2,odor_label{ic},opts.conc_separator,deblank(u{1})),'.0','');
                    odor_label_noorigin{ic}=odor_label{ic};
                end
                if opts.origin_keep_label>0
                    odor_label{ic}=cat(2,odor_label{ic},opts.origin_separator,origin_select);
                    if opts.origin_keep_label>1
                        odor_label_noorigin{ic}=odor_label{ic};
                    end
                end
                concs_first(ic)=v(1);
            end
            if length(unique(concs_first))<length(concs_first)
                disp(sprintf('warning: odorant %12s in %6s has two or more entries with same concentration',odorants{io},origin_select));
            end
            t_oc(:,'odor')=odor_label;
            t_oc_nol=t_oc;
            t_oc_nol(:,'odor')=odor_label_noorigin;
            switch opts.conc_select_all
                case 1
                    conc_ptrs=[1:n_concs];
                case 0
                    conc_ptrs=min(find(concs_first==max(concs_first)));
                case -1
                    conc_ptrs=min(find(concs_first==min(concs_first)));
            end
            t_origin=[t_origin;t_oc(conc_ptrs,:)];
            t_byorigin_nolabel=[t_byorigin_nolabel;t_oc_nol(conc_ptrs,:)];
        end
        t_byorigin{k}=t_byorigin_nolabel;
        t_combined=[t_combined;t_origin];
    end %k (origins)
    %average any odorants with identical names (may include concentration or source)
    for k=1:n_origins
        t_byorigin{k}=hlid_orn_tables_average(t_byorigin{k},opts.last_meta_column);
    end
    t_combined=hlid_orn_tables_average(t_combined,opts.last_meta_column);
    %stim names will be based on whether multiple concentrations may be present, and multiple origins, and, whether to average by origin
    disp(sprintf(' after selection: %2.0f entries, %3.0f unique odor labels',size(t_combined,1),...
        length(cellstr(table2array(unique(t_combined(:,'odor')))))...
        ));
else
    disp('no tables found');
end
%
opts_used=opts;
return
end

function t_av=hlid_orn_tables_average(t,lmc)
%average table data across rows with identical stimulus names
%
%conc and origin columns become cell arrays, though will be singletons if there is no averaging
%lmc is the last column of metadata in t, typically 'diagF'
%first column of metadata in t is assumed to be 'odor'
%entries that match in first column are averaged and later entries are concatenated into a cell array
%t_av has a new second column, navg, number averaged
%
stims=cellstr(table2array(t(:,'odor')));
data_col_ptr=strmatch(lmc,t.Properties.VariableNames,'exact');
t_av=[];
unique_stims=unique(stims);
metadata_names=t.Properties.VariableNames(1:data_col_ptr);
n_meta=length(metadata_names);
for k=1:length(unique_stims)
    rows=strmatch(unique_stims{k},stims,'exact');
    s=struct;
    for n=2:n_meta 
        s.(metadata_names{n})=cell(1,length(rows));
    end
    %conc and origin become cell arrays
    for m=1:length(rows)
        for n=2:n_meta
            mn=metadata_names{n};
            s.(mn){1,m}=char(cellstr(table2array(t(rows(m),mn))));
        end
    end
    t_meta=table('Size',[1 data_col_ptr],'VariableTypes',["string",repmat("cell",1,n_meta-1)]);
    t_meta.Properties.VariableNames=t.Properties.VariableNames(1:data_col_ptr);
    t_meta(1,'odor')=t(rows(1),'odor');
    t_counts=table('Size',[1 1],'VariableTypes',"double");
    t_counts.Properties.VariableNames={'navg'};
    for n=2:n_meta
        mn=metadata_names{n};
        if length(unique(s.(mn)))>=2
            t_meta{1,mn}={s.(mn)}; %cell array
        else
            t_meta{1,mn}={s.(mn){1}}; %singleton
        end
    end
    t_counts{1,1}=length(rows);
    t_data=mean(t(rows,data_col_ptr+1:end),1);
    t_av=[t_av;[t_counts,t_meta,t_data]];
end
t_av=t_av(:,[2 1 3:end]); %switch odor and navg columns
t_av=sortrows(t_av,1); %sort on odor
return
end
