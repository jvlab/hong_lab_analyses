function [data,tables,table_selected,opts_used]=hlid_orn_tables_read(opts)
% [data,tables,table_selected,opts_used]=hlid_orn_tables_read(opts) reads and selects ORN data from tables created by Jon Drover
% 
% file names may be passed or will be requested if opts field is present but empty
%
%  opts: options, can be omitted
%     files: cell array of file names; if omitted or blank, requested from gui
%     path_orn_tables: default path to table data
%     name_filter: name filter for ui getfile
%     table_name: name of variable in each file that contains the data file, defaults to 'T'
%     origin_select_all: 1 to select all (default), 0 to use origin_select_list
%     origin_select_list: string or cell array of strings of origins to select (requested if empty)
%     origin_keep_label: 1 to keep origin label stim label (default), 0 to omit (requested if empty)
%     panel_diag_select: 1 for panel, 2 for diagnostics, 3 for both (default: 1)
%     conc_select_all: 1 to use all concentrations, 0 to just use highest, -1 to just use lowest; default is 1
%     conc_keep_label: 1 to keep concentration label with stim label, 0 to omit, default is max(conc_select_all,0)
%   
%  data: coordinate structure, suitable for rs package
%  tables: the raw tables
%  table_selected: table after selection by origin, concentration, etc.
%  opts_used:options used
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
%
panel_diag_strings={'panel','diag','panel+diag'};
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
nfiles=length(opts.files);
k_read=0;
tables=cell(1,nfiles);
table_concat=[];
table_selected=[];
for k=1:nfiles
    fullname=(cat(2,opts.path_orn_tables,filesep,opts.files{k}));
    fullname=strrep(cat(2,fullname,'.mat'),'.mat.mat','.mat');
    if exist(fullname,'file')
        m=load(fullname);
        if isfield(m,opts.table_name)
            T=m.(opts.table_name);
            if istable(T)
                k_read=k_read+1;
                tables{k}=T;
                if k_read==1
                    table_concat=T;
                else
                    table_concat=[table_concat;T];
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
if ~isempty(table_concat)
    %
    %select based on origin
    %
    origin_list=cellstr(table2array(unique(table_concat(:,'origin'))));
    odorant_list=cellstr(table2array(unique(table_concat(:,'odor'))));
    n_origins=length(origin_list);
    n_odorants=length(odorant_list);
    disp(sprintf('concatenated orn data table from %2.0f files:',k_read));
    disp(sprintf('before selection: %2.0f entries, %2.0f origins, %3.0f unique odor labels',...
        size(table_concat,1),n_origins,n_odorants));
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
    %
    if isempty(opts.origin_keep_label)
        opts.origin_keep_label=getinp('1 to keep origin label in stim label, 0 to omit','d',[0 1],double(length(origin_list)>1));
    end

    if isempty(opts.conc_select_all)
        opts.conc_select_all=getinp('1 to use all concentrations, 0 to just use highest, -1 to just use lowest','d',[-1 1],1);
    end
    if isempty(opts.conc_keep_label)
        opts.conc_keep_label=getinp('1 to keep concentration label in stim label, 0 to omit','d',[0 1],max(opts.conc_select_all,0));
    end
    table_origin=[];
    n_odorants_each=zeros(length(opts.origin_select_list));
    for k=1:length(opts.origin_select_list)
        origin_select=opts.origin_select_list{k};
        t_origin_allconc=table_concat(table_concat.origin==origin_select,:);
        odorants=cellstr(table2array(unique(t_origin_allconc(:,'odor'))));
        n_odorants_each(k)=length(odorants);
        disp(sprintf(' for origin %6s: %4.0f entries, %3.0f unique odor labels.',origin_select,size(t_origin_allconc,1),n_odorants_each(k)));
        %
        t_origin=[];
        %
        %within each panel, select based on concentration
        %also add origin and concentration to label
        %
        for io=1:n_odorants_each(k)
            t_oc=t_origin_allconc(t_origin_allconc.odor==odorants{io},:);
            concs_cell=table2cell(t_oc(:,'conc')); %concentration entry may be a non-singleton
            n_concs=size(concs_cell,1);
            concs_first=zeros(n_concs,1);
            odor_label=cellstr(t_oc{:,'odor'});
            for ic=1:n_concs
                u=cellstr(concs_cell{ic});
                v=str2num(u{1});
                if opts.conc_keep_label
                    odor_label{ic}=strrep(cat(2,odor_label{ic},opts.conc_separator,deblank(u{1})),'.0','');
                end
                if opts.origin_keep_label
                    odor_label{ic}=cat(2,odor_label{ic},opts.origin_separator,origin_select);
                end
                concs_first(ic)=v(1);
            end
            if length(unique(concs_first))<length(concs_first)
                disp(sprintf('warning: odorant %12s in %6s has two or more entries with same concentration',odorants{io},origin_select));
            end
            t_oc(:,'odor')=odor_label;
            switch opts.conc_select_all
                case 0
                    concs_ptrs=[1:n_concs];
                case 1
                    concs_ptrs=min(find(concs_first==max(concs_first)));
                case -1
                    concs_ptrs=min(find(concs_first==min(concs_first)));
            end
            t_origin=[t_origin;t_oc(concs_ptrs,:)];
        end
        table_origin=[table_origin;t_origin];
    end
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
    table_panel=table_origin(table_origin.diagF=='panel',:);
    table_diag=table_origin(table_origin.diagF=='diag',:);
    switch opts.panel_diag_string
        case 'panel'
            table_pd=table_panel;
        case 'diag'
            table_pd=table_diag;
        case 'panel+diag'
            table_pd=[table_panel;table_diag];
    end
    %
    %select based on concentration (max, all)
    %
    table_conc=table_pd;
    %do stim names
    %av erage any odornats with identical names (may include concentration or source) and averaging
    %stim names will be based on whether multiple concentrations may be present, and multiple origins, and, whether to average by origin
    table_selected=table_conc;
    disp(sprintf(' after selection: %2.0f entries, %2.0f origins, %3.0f unique odor labels',size(table_selected,1),...
        length(cellstr(table2array(unique(table_selected(:,'origin'))))), ...
        length(cellstr(table2array(unique(table_selected(:,'odor')))))...
        ));
else
    disp('no tables found');
end
%
opts_used=opts;
return
end
