classdef KoornTimeSeries < TimeSeries
    % KOORNTIMESERIES 该类为Koornwinder多项式坐标时间序列的类，属于TimeSeries类的子类
    % 除TimeSeries类包含的3个属性维数Dim，t序列TData，x序列XData外
    % 还有额外一个属性：约化阶数KoornOrder
    
    properties
        KoornOrder
    end
    
    methods
        function obj = KoornTimeSeries(t,x,dim,N_koorn)
            % KOORNTIMESERIES 构造该类一个对象的方式有二
            % KoornTimeSeries(t,x,dim)
            % KoornTimeSeries(t,x,dim,N_koorn)
            obj@TimeSeries(t,x,dim)
            switch nargin
                case 3
                    obj.KoornOrder = round(size(x,1)/dim);
                case 4
                    obj.KoornOrder = N_koorn;
                otherwise
                    error('KoornTimeSeries：阿弥诺斯，参数过多或过少，请输入t,x,dim或t,x,dim,N_koorn');
            end
        end
        
        function obj = set.KoornOrder(obj,N_koorn)
            obj.KoornOrder = N_koorn;
        end
        function origin_TimeSeries = goto_origin(obj)
            if isequal(class(obj),'KoornTimeSeries')
                tmp = gk_sol_to_origin(obj.Dim,obj.XData);
                origin_TimeSeries = TimeSeries(obj.TData,tmp,obj.Dim);
            else
                error('KoornTimeSeries：阿弥诺斯，该时间序列并非KoornTimeSeries类')
            end
        end
        function plot_K(obj)
            for draw_num = 1:obj.KoornOrder
                for current_dim = 1:obj.Dim
                    subplot(obj.Dim,obj.KoornOrder,(current_dim-1)*obj.KoornOrder+draw_num)
                    hold on;
                    grid on;
                    plot(obj.TData,obj.XData(current_dim+(draw_num-1)*obj.Dim,:),'k')
                    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$y_{',num2str(current_dim+(draw_num-1)*obj.Dim),'}$'],'fontsize',13,'Interpreter','latex');
                end
            end
            drawnow
        end
    end
end

