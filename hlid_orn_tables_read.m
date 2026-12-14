function [data,tables,table_selected,opts_used]=hlid_orn_tables_read(opts)
% [data,tables,table_selected,opts_used]=hlid_orn_tables_read(opts) reads and selects ORN data from tables created by Jon Drover
% 
% file names may be passed or will be requested via graphical interface
%
%  opts: options, can be omitted
%     files: cell array of file names; if omitted or blank, requested from gui
%     path_orn_tables: default path to table data
%     name_filter: name filter for ui getfile
%     table_name: name of variable in each file that contains the data file, defaults to 'T'
%     origin_select_all: 1 to select all (default), 0 to use origin_select_list
%     origin_select_list: string or cell array of strings of origins to select
%     panel_diag_select: 1 for panel, 2 for diagnostics, 3 for both (default: 1)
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
opts=filldefault(opts,'panel_diag_select',1);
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
    disp(sprintf('before selection: %2.0f entries, %2.0f origins, %3.0f unique odors',...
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
    table_origin=[];
    n_odorants_each=zeros(length(opts.origin_select_list));
    for k=1:length(opts.origin_select_list)
        t_origin=table_concat(table_concat.origin==opts.origin_select_list{k},:);
        n_odorants_each(k)=length(cellstr(table2array(unique(t_origin(:,'odor')))));
        disp(sprintf(' for origin %6s: %4.0f entries, %3.0f unique odors.',opts.origin_select_list{k},size(t_origin,1),n_odorants_each(k)));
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
    %do stim names and averaging
    %stim names will be based on whether multiple concentrations may be present, and multiple origins, and, whether to average by origin
    table_selected=table_conc;
    disp(sprintf(' after selection: %2.0f entries, %2.0f origins, %3.0f unique odors',size(table_selected,1),...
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
