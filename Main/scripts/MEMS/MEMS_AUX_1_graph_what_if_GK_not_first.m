load('MEMS_data_20241112.mat')
time_per_step = 0.01;
interval = round(time_per_step/step);
length_per_func = tau_1_tilde/step;
starttime = 1+round(410*length(T)/1000);
endtime = round(415*length(T)/1000);

i_tmp = 1;

for k = starttime:interval:endtime
    t_tmp = T_full(k:k+length_per_func);
    t_start = T_full(k+length_per_func)*ones(1,length_per_func+1);
    x_tmp = u_origin_full(:,k:k+length_per_func);
    % figure(8)
    % hold on;
    % plot3(t_start,t_tmp,x_tmp(2,:),'r');
    figure(9)
    hold on;
    plot(t_tmp,x_tmp(2,:),'r');
    % plot(t_tmp(end),x_tmp(2,end),'b.');

end

for k = starttime:interval:endtime
    t_tmp = T_full(k:k+length_per_func);
    t_start = T_full(k+length_per_func)*ones(1,length_per_func+1);
    x_tmp = u_koorn_2_origin_full(:,k:k+length_per_func);
    figure(9)
    hold on;
    plot(t_tmp,x_tmp(2,:),'b','LineWidth',0.1);
    % plot(t_tmp(end),x_tmp(2,end),'b.');

end

for k = starttime:interval:endtime
    t_tmp = T_full(k:k+length_per_func);
    t_start = T_full(k+length_per_func)*ones(1,length_per_func+1);
    x_tmp_2 = koorn_coeff_2_FDE_func(t,u_koorn(:,k),dim,N_koorn,'assigned_all',koorn_poly_all);
    % figure(10)
    % hold on;
    % plot3(t_start,t_tmp,x_tmp_2(2,:),'k');
    figure(9)
    hold on;
    if i_tmp == 5
        plot(t_tmp,x_tmp_2(2,:),'Color', 1/255*[184 27 54],'LineWidth',2);
        plot(t_tmp(end),x_tmp_2(2,end),'Marker', '*', 'Color', 1/255*[184 27 54], 'MarkerSize', 8);
    else
        if i_tmp == 6
            plot(t_tmp,x_tmp_2(2,:),'Color', 1/255*[245 199 26],'LineWidth',2);
            plot(t_tmp(end),x_tmp_2(2,end),'Marker', '*', 'Color', 1/255*[245 199 26], 'MarkerSize', 8);
        else
            plot(t_tmp,x_tmp_2(2,:),'k');
        end
    end

    if i_tmp > 7
        plot(t_tmp(end),x_tmp_2(2,end),'b*','MarkerSize',8);
    end
    i_tmp = i_tmp + 1;
    
end

zp = BaseZoom();
zp.run;
zp.run;
zp.run;