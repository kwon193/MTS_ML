function signal = Earthquake(t,data_history)
    if t > data_history(1,end)
        signal = 0;
    else
        signal = interp1(data_history(1,:),data_history(2,:),t,'pchip');
    end
end