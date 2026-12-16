%hlid_vi_coords_behav_do: calculate regression against behavior and plot
%
% See also: HLID_VI_COORDS_BEHAV_AUTO_RS, HLID_VI_COORDS_BEHAV_RS, RS_DISP_COORDSETS.
%
if ~exist('if_savefig') if_savefig=0; end
if ~exist('if_closefig') if_closefig=0; end
if ~exist('fig_prefix') fig_file_prefix=[]; end
%
mean_beh=mean(data_beh,2);
range_mean_beh=[min(mean_beh),max(mean_beh)];
std_beh=std(data_beh,0,2);
range_std_beh=[min(std_beh),max(std_beh)];
%
if ~exist('colors_beh') colors_beh=[1 0 0;0 1 1]; end
if ~exist('disk_segs') disk_segs=64; end %set to0 to suppress the disk in dim 3 plot
if ~exist('disk_color') disk_color=mean(colors_beh,1); end
if ~exist('sizes_beh') sizes_beh=[30;15]; end %render std dev by symbol size (smaller std is bigger symbol)
%
for iset=1:nsets
    typenames=data_read.sas{iset}.typenames;
    nstims=length(typenames);
    ptrs_beh=zeros(1,nstims_beh);
    for k=1:nstims_beh
        ptr_beh=strmatch(typenames_beh{k},typenames,'exact');
        if length(ptr_beh)~=1
            ptr_beh=0;
        end
        ptrs_beh(k)=ptr_beh;
    end
    filename=strrep(strrep(data_read.sets{iset}.label_long,'/',filesep),'\',filesep);
    filename_end=max(find(cat(2,filesep,filename)==filesep));
    filename_short=filename(filename_end:end);
    filename_short=strrep(filename_short,'.mat','');
    disp(sprintf('analyzing %s',filename_short));   
    if any(ptrs_beh==0)
        disp(sprintf('no coords for %1.0f behaviors found in %s',sum(ptrs_beh==0),filename_short));
    end
    y=mean_beh(find(ptrs_beh>0)); %regress agains behaviors that have coordinates
    pvals=zeros(dmax,1);
    frats=zeros(dmax,1);
    rsquareds=zeros(dmax,1);
    rsquareds_drop=zeros(dmax,1);
    rmse=zeros(dmax,1);
    rmse_drop=zeros(dmax,1);
    b=cell(dmax,1);
    b_intvl=cell(dmax,1);
    b_drop=cell(dmax,1);
    sig_string=cell(dmax,1);
    for dim=1:dmax
        coords=data_read.ds{iset}{dim};
        x=coords(ptrs_beh(ptrs_beh>0),:); %regress against behaviors that have coords
        n=size(x,1);
        [b{dim},b_intvl{dim},r,r_intvl,stats]=regress(y,[ones(n,1),x]); %add a constant term
        disp(sprintf(' dim %1.0f: regressors (constant and each pc), and 0.95 confidence limits',dim))
        disp([b{dim},b_intvl{dim}]')
        for k=1:dim
            if sign(b_intvl{dim}(k+1,1))==sign(b_intvl{dim}(k+1,2))
                sig_string{dim}=cat(2,sig_string{dim},sprintf(' dim %2.0f ',k));
            else
                sig_string{dim}=cat(2,sig_string{dim},'        ');
            end
        end
        %stats: the R-square statistic, the F statistic, p value for the full model, and an estimate of the error variance.
%       disp(sprintf('   p=%6.4f, F=%8.4f, R^2=%6.4f, from stats',stats(3),stats(2),stats(1)));
        %recalculate stats, first principles
        y_pred=[ones(n,1),x]*b{dim};
        ss_model=sum((y_pred-mean(y)).^2);
        ss_error=sum((y-y_pred).^2);
        frats(dim)=(ss_model/dim)/(ss_error/(n-dim-1));
        pvals(dim)=1-fcdf(frats(dim),dim,n-dim-1);
        rsquareds(dim)=corr(y,y_pred).^2;
%       disp(sprintf('   p=%6.4f, F=%8.4f, R^2=%6.4f, recalc',p,frat,Rsquared));
        %
        if abs(pvals(dim)-stats(3))>tol
            disp(sprintf('mismatch of p: %7.3f (matlab) vs %7.3f (recalc)',pvals(dim),stats(3)));
        end
        if abs(frats(dim)-stats(2))>tol
            disp(sprintf('mismatch of F-ratio: %7.3f (matlab) vs %7.3f (recalc)',frats(dim),stats(2)));
        end
        if abs(rsquareds(dim)-stats(1))>tol
            disp(sprintf('mismatch of R-squared: %7.3f (matlab) vs %7.3f (recalc)',rsquareds(dim),stats(1)));
        end
        y_pred_drop=zeros(n,1);
        for k=1:n
            i_drop=setdiff([1:n],n);
            x_drop=x(i_drop,:);
            y_drop=y(i_drop,:); 
            b_drop{dim}=regress(y_drop,[ones(n-1,1),x_drop]);
            y_pred_drop(k)=[1 x(k,:)]*b_drop{dim};
        end
        ss_error_drop=sum((y-y_pred_drop).^2);
        rmse(dim)=sqrt(ss_error/n);
        rmse_drop(dim)=sqrt(ss_error_drop/n);
        rsquareds_drop(dim)=corr(y,y_pred_drop).^2;
    end %dim
    disp('   dim     p    f-ratio      R^2    rmse     R^2_drop rmse_drop   signif regressors');
    for dim=1:dmax
        disp(sprintf('%5.0f  %7.3f %7.4f    %7.4f %7.4f    %7.4f %7.4f         %s',dim,pvals(dim),frats(dim),rsquareds(dim),rmse(dim),rsquareds_drop(dim),rmse_drop(dim),sig_string{dim}))
    end
    std_beh_have=std(data_beh(ptrs_beh>0,:),0,2);
    rmse_beh=sqrt(mean(std_beh_have.^2));
    disp(sprintf(' rms dev for behavior: %7.4f',rmse_beh));
    %
    %plot
    %
    if ~isempty(dims_plot)
        for dim_plot=dims_plot
            opts_disp.set_select=1;
            opts_disp.dim_select=dim_plot;
            %
            if if_plain
                %simple plot, all points black
                data_read_oneset=rs_extract_coordsets(data_read,iset);
                aux_disp=rs_disp_coordsets(data_read_oneset,setfield(aux,'opts_disp',opts_disp));
                set(gcf,'Name',sprintf('dim %1.0f, %s',dim_plot,filename_short));
                %
                axes('Position',[0.01,0.04,0.01,0.01]); %for text
                text(0,0,filename_short,'Interpreter','none','FontSize',8);
                axis off;
            end
            %
            %plot with custom colors for each point: make each point a different set
            %callouts will have slightly different lengths, since they are normalized by rms within each set
            %
            ptrs_beh_have=ptrs_beh(ptrs_beh>0);
            %
            data_indiv=struct;
            data_indiv.sets=cell(1,nstims);
            data_indiv.sas=cell(1,nstims);
            data_indiv.ds=cell(1,nstims);
            for istim=1:nstims
                data_indiv.sets{istim}=data_read.sets{iset};
                data_indiv.sets{istim}.nstims=1;
                data_indiv.sas{istim}=data_read.sas{iset};
                data_indiv.sas{istim}.nstims=1;
                data_indiv.sas{istim}.typenames=data_read.sas{iset}.typenames(istim);
                data_indiv.sas{istim}.btc_specoords=data_read.sas{iset}.btc_specoords(istim,:);
                data_indiv.ds{istim}=data_read.ds{iset};
                for dq=1:length(data_indiv.ds{istim})
                    data_indiv.ds{istim}{dq}=data_indiv.ds{istim}{dq}(istim,:);
                end
            end
            opts_disp_indiv=opts_disp;
            opts_disp_indiv.data_label_setsel_method='all';
            opts_disp_indiv.set_select=[1:nstims]; %each set is a different stimulus
            opts_disp_indiv.data_label_typenames_vary=1;
            opts_disp_indiv.callout_center=mean(data_read.ds{iset}{dim_plot},1);
            opts_disp_indiv.callout_colors='set_colors';
            opts_disp_indiv.set_colors=cell(1,n);
            %assign behavior value to each point based on data_indiv.sas{istim}.typenames          
            for istim=1:nstims
                if ismember(istim,ptrs_beh)
                    k=find(ptrs_beh==istim);
                    frac_beh=(y(k)-range_mean_beh(1))/diff(range_mean_beh);
                    opts_disp_indiv.set_colors{istim}=[(1-frac_beh) frac_beh]*colors_beh;
                    % [y(index_beh) opts_disp_indiv.set_colors{k}]
                    frac_std=(std_beh(k)-range_std_beh(1))/diff(range_std_beh);
                    size_std=[(1-frac_std) frac_std]*sizes_beh;
                    opts_disp_indiv.set_markersizes(istim)=round(size_std);
                    % [k std_beh(istim) frac_std size_std]
                    % typenames{k}
                    opts_disp_indiv.set_markers{istim}='.';
                else
                    opts_disp_indiv.set_colors{istim}='k';
                    opts_disp_indiv.set_markersizes(istim)=marker_size_nobeh;
                    opts_disp_indiv.set_markers{istim}='o';
                end
            end
            %
            aux_disp_indiv=rs_disp_coordsets(data_indiv,setfield(aux,'opts_disp',opts_disp_indiv));
            set(gcf,'Name',sprintf('dim %1.0f, %s',dim_plot,filename_short));
            %
            %plot vectors corresponding to what the regressors project on
            %
            coord_groups=aux_disp_indiv.opts_disp.coord_groups;
            axis_handles=aux_disp_indiv.opts_disp.axis_handles;
            for isub=1:length(axis_handles)
                axes(axis_handles{isub});
                hold on;
                cg=coord_groups(isub,:);
                vec=b{dim_plot}(1+cg); %first entry of b is constant term
                coords=data_read.ds{iset}{dim_plot}(:,cg);
                coord_mean=mean(coords,1);
                coord_scale=sqrt(mean(coords(:).^2)); %scale of coordinates
                vec_scale=coord_scale*vec./sqrt(sum(vec.^2)); %normalized
                %show a needle
                for im=1:2
                    im_sign=-3+2*im;
                    if dim_plot>=3
                        hp=plot3(coord_mean(1)+[0 im_sign*vec_scale(1)],coord_mean(2)+[0 im_sign*vec_scale(2)],coord_mean(3)+[0 im_sign*vec_scale(3)],'k');
                    else
                        hp=plot(coord_mean(1)+[0 im_sign*vec_scale(1)],coord_mean(2)+[0 im_sign*vec_scale(2)],'k');
                    end
                    set(hp,'LineWidth',line_width);
                    set(hp,'Color',colors_beh(im,:));
                end
                %show an orthogonal disk if >=3 dims
                if dim_plot>=3 & disk_segs>0
                    [basis,onb]=extorthb(vec_scale);
                    disk_vecs=onb(:,[2 3])*coord_scale*[cos([0:disk_segs]*2*pi/disk_segs);sin([0:disk_segs]*2*pi/disk_segs)];
                    hdisk=plot3(coord_mean(1)+disk_vecs(1,:),coord_mean(2)+disk_vecs(2,:),coord_mean(3)+disk_vecs(3,:),'k');
                end
            end
            %
            axes('Position',[0.01,0.02,0.01,0.01]); %for text
            text(0,0,filename_short,'Interpreter','none','FontSize',8);
            axis off;
            axes('Position',[0.01,0.05,0.01,0.01]); %for text
            text(0,0,sprintf('regression p-value: %7.5f, R^2: %7.5f, drop-one R^2: %7.5f',pvals(dim_plot),rsquareds(dim_plot),rsquareds_drop(dim_plot)),'FontSize',8);
            axis off;
            axes('Position',[0.01,0.07,0.01,0.01]); %for text
            text(0,0,sprintf('rmse for behavior: %8.5f, for regression: %8.5f, for drop-one regression: %8.5f',...
                rmse_beh,rmse(dim_plot),rmse_drop(dim_plot)),'FontSize',8);
            axis off;
            axes('Position',[0.5,0.02,0.01,0.01]); %for text
            text(0,0,cat(2,'behavioral data: ',beh_string),'Interpreter','none','FontSize',8);
            axis off;
            if if_savefig
                fig_file=cat(2,fig_prefix,'_',beh_string,'_d',sprintf('%1.0f',dim_plot),'_',filename_short);
                savefig(fig_file);
                disp(sprintf('figure saved as %s',fig_file));
            end
            if if_closefig
                close(gcf);
            end
        end %dims_plot
    end %dims_plot empty?
end %iset
