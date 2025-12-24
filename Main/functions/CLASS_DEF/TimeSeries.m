classdef TimeSeries
    % TIMESERIES 该类为时间序列的基本类
    % 本类含有三个属性，包括维数Dim，t序列TData，x序列XData
    properties
        TData
        XData
        Dim
    end
    
    methods
        function obj = TimeSeries(t,x,dim)
            % TIMESERIES 构造该类一个对象的方式有二
            % TimeSeries(t,x,dim)
            % TimeSeries(t,x)
            switch nargin
                case 0
                    obj.TData = [];
                    obj.XData = [];
                    obj.Dim = [];
                case 1
                    obj.TData = [];
                    obj.XData = [];
                    obj.Dim = [];
                    warning('TIME_SERIES：仅仅输入时间变量是没有意义的');
                case 2
                    obj.TData = t;
                    obj.XData = x;
                    obj.Dim = size(x,2);
                case 3
                    obj.TData = t;
                    obj.XData = x;
                    obj.Dim = dim;
                otherwise
                    error('TIME_SERIES：阿弥诺斯，参数过多');
            end
        end
        
        function obj = set.Dim(obj,dim)
            obj.Dim = dim;
        end
        function obj = set.TData(obj,t)
            obj.TData = t;
        end
        function obj = set.XData(obj,x)
            obj.XData = x;
        end

        function plot(obj)
            if isequal(class(obj),'KoornTimeSeries')
                error('TIME_SERIES：阿弥诺斯，该多项式属于Koornwinder多项式，不建议这么画图');
            else
                for current_dim = 1:obj.Dim
                    subplot(1,obj.Dim,current_dim);
                    grid on;
                    hold on;
                    plot(obj.TData,obj.XData(current_dim,:),'k');
                    xlabel ('$t$','fontsize',13,'Interpreter','latex') ; ylabel (['$x_{',num2str(current_dim),'}$'],'fontsize',13,'Interpreter','latex');
                end
                drawnow
            end
        end

    end
end

