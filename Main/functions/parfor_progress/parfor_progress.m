function percent = parfor_progress(N)
%PARFOR_PROGRESS Progress monitor (progress bar) that works with parfor.
%   PARFOR_PROGRESS works by creating a file called parfor_progress.txt in
%   your working directory, and then keeping track of the parfor loop's
%   progress within that file. This workaround is necessary because parfor
%   workers cannot communicate with one another so there is no simple way
%   to know which iterations have finished and which haven't.
%
%   PARFOR_PROGRESS(N) initializes the progress monitor for a set of N
%   upcoming calculations.
%
%   PARFOR_PROGRESS updates the progress inside your parfor loop and
%   displays an updated progress bar.
%
%   PARFOR_PROGRESS(0) deletes parfor_progress.txt and finalizes progress
%   bar.
%
%   To suppress output from any of these functions, just ask for a return
%   variable from the function calls, like PERCENT = PARFOR_PROGRESS which
%   returns the percentage of completion.
%
%   Example:
%
%      N = 100;
%      parfor_progress(N);
%      parfor i=1:N
%         pause(rand); % Replace with real code
%         parfor_progress;
%      end
%      parfor_progress(0);
%
%   See also PARFOR.

% By Jeremy Scheff - jdscheff@gmail.com - http://www.jeremyscheff.com/

% 11/24/2024 Modified by Zhong Liu. The program can show ETA(Estimated Time Arriving) now.

error(nargchk(0, 1, nargin, 'struct'));

if nargin < 1
    N = -1;
end

percent = 0;
w = 50; % Width of progress bar

if N > 0
    f = fopen('parfor_progress.txt', 'w');
    f2 = fopen('parfor_eta.txt','w');
    if f<0 || f2<0
        error('Do you have write permissions for %s?', pwd);
    end
    fprintf(f, '%d\n', N); % Save N at the top of progress.txt
    fprintf(f2, '%f\n', N);
    fclose(f);
    fclose(f2);

    if nargout == 0
        format_str = ['%0', num2str(length(num2str(N))), 'd']; % 创建格式化字符串
        eta_now_iter_str = sprintf(format_str, 0);
        eta_h_str = sprintf('%03d', 0); % Format hours with leading zero if necessary
        eta_min_str = sprintf('%02d', 0); % Format minutes with leading zero if necessary
        eta_s_str = sprintf('%02d', 0); % Format seconds with leading zero if necessary

        disp(['  0%[>', repmat(' ', 1, w), ']',...
            '已迭代次数', eta_now_iter_str, '/', num2str(N), '，剩余时间', eta_h_str, 'hrs', eta_min_str, 'min', eta_s_str, 'sec.']);
    end
elseif N == 0
    f = fopen('parfor_progress.txt', 'r');
    progress = fscanf(f, '%d');
    fclose(f);

    format_str = ['%0', num2str(length(num2str(progress(1)))), 'd']; % 创建格式化字符串
    eta_now_iter_str = sprintf(format_str, progress(1));
    eta_h_str = sprintf('%03d', 0); % Format hours with leading zero if necessary
    eta_min_str = sprintf('%02d', 0); % Format minutes with leading zero if necessary
    eta_s_str = sprintf('%02d', 0); % Format seconds with leading zero if necessary

    delete('parfor_progress.txt');
    delete('parfor_eta.txt');
    percent = 100;

    if nargout == 0
        disp([repmat(char(8), 1, (w+37+2*length(num2str(progress(1))))), newline, '100%[', repmat('=', 1, w+1), ']',...
             '已迭代次数', eta_now_iter_str, '/', num2str(progress(1)), '，剩余时间', eta_h_str, 'hrs', eta_min_str, 'min', eta_s_str, 'sec.']);
    end
else
    if ~exist('parfor_progress.txt', 'file')  || ~exist('parfor_eta.txt', 'file')
        error('parfor_progress.txt or parfor_eta.txt not found. Run PARFOR_PROGRESS(N) before PARFOR_PROGRESS to initialize parfor_progress.txt.');
    end

    f = fopen('parfor_progress.txt', 'a');
    fprintf(f, '1\n');
    fclose(f);

    f2 = fopen('parfor_eta.txt', 'a');
    time_now = num2str(toc);
    fprintf(f2, [time_now,'\n']);
    fclose(f2);

    f = fopen('parfor_progress.txt', 'r');
    progress = fscanf(f, '%d');
    fclose(f);
    percent = (length(progress)-1)/progress(1)*100;

    f2 = fopen('parfor_eta.txt', 'r');
    eta = fscanf(f2, '%f');
    fclose(f2);

    % pool = gcp('nocreate');
    % if ~isempty(pool)
    % numWorkers = pool.NumWorkers;  这一块有问题，单线程计算得到8，多线程计算得到1，拟马
    % else
    %     numWorkers = 1;
    % end
    numWorkers = 8;

    eta = 1/numWorkers*sum(eta(2:end))*(progress(1)-length(progress)+1)/(length(progress)-1);
    eta_h = floor(eta/3600);
    eta_min = floor((eta-3600*eta_h)/60);
    eta_s = floor(eta-3600*eta_h-60*eta_min);

    if nargout == 0
        perc = sprintf('%3.0f%%', percent); % 4 characters wide, percentage
        format_str = ['%0', num2str(length(num2str(progress(1)))), 'd']; % 创建格式化字符串
        eta_now_iter_str = sprintf(format_str, length(progress)-1);
        eta_h_str = sprintf('%03d', eta_h); % Format hours with leading zero if necessary
        eta_min_str = sprintf('%02d', eta_min); % Format minutes with leading zero if necessary
        eta_s_str = sprintf('%02d', eta_s); % Format seconds with leading zero if necessary
        disp([repmat(char(8), 1, (w+37+2*length(num2str(progress(1))))), newline, perc, '[', repmat('=', 1, round(percent*w/100)), '>', repmat(' ', 1, w - round(percent*w/100)), ']',....
            '已迭代次数', eta_now_iter_str, '/', num2str(progress(1)), '，剩余时间', eta_h_str, 'hrs', eta_min_str, 'min', eta_s_str, 'sec.']);
    end
end
