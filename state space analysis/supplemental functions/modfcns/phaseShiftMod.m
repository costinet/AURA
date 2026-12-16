function [tso,swveco] = phaseShiftMod(ts,swvec, phase, propName, propVal)
%PHASESHIFTMOD shift modulation signals
%
%   [ts,swvec] = phaseShiftMod(ts,swvec, phase) uses phase in radians
%
%   [ts,swvec] = phaseShiftMod(ts,swvec, phase, 'propertyNAme', propertyVal)
%       properties include 'phaseUnits' which can be 'rad' (default),
%       'deg', or 's'

    arguments
        ts (1,:) {mustBeNumeric,mustBeReal,mustBeNonnegative}
        swvec {mustBeNumeric,mustBeReal,mustMatchts(ts,swvec)}
        phase {mustBeNumeric,mustBeReal}
    end
    arguments (Repeating)
        propName {mustBeMember(propName,["phaseUnits"])}
        propVal {mustBeMember(propVal,["rad","deg", "time", "s"])}
    end

    if isempty(propVal)
        phaseUnits = 'rad';
    else
        phaseUnits = propVal{strcmp(propName{:},'phaseUnits')};
    end

    Ts = sum(ts);

    if strcmp(phaseUnits, 'rad')
        tphi = mod(phase/(2*pi)*Ts,Ts);
    elseif strcmp(phaseUnits, 'deg')
        tphi = mod(phase/(360)*Ts,Ts);
    elseif strcmp(phaseUnits, 'time') || strcmp(phaseUnits, 's')
        tphi = mod(phase,Ts);
    end

    if tphi == 0
        tso = ts;
        swveco = swvec;
        return
    end

    cumts = cumsum(ts) + tphi;

    if tphi >= 0
        brk = find(cumts > Ts, 1);
        rshift = sum(cumts > Ts);

        if ~isempty(brk)
            if ~any(cumts == Ts)
                cumts = [cumts(1:brk-1), Ts, cumts(brk:end) - Ts];
                swveco = [swvec(1:brk-1,:); swvec(brk,:); swvec(brk:end,:)];
            else
                % one interface falls exactly on wrap point
                cumts = [cumts(1:brk-1), cumts(brk:end) - Ts];
                swveco = [swvec(1:brk-1,:); swvec(brk:end,:)];
                % error('This phase shift puts a switching action exactly at the end of the period')
            end

            swveco = circshift(swveco,rshift,1);    
            tso = diff([0 circshift(cumts,rshift)]); 
        end
    else
        %This shouldn't be reachable.
        error('negative values should be wrapped')
    end

    zeroints = tso <= 10*max(eps(tso));
    tso(zeroints) = [];
    swveco(zeroints,:) = [];
end

function mustMatchts(ts,swvec)
    if ~isequal(size(swvec,1),numel(ts))
        eid = 'Size:notEqual';
        msg = 'The number of rows of swvec must match the number of columns of ts';
        error(eid,msg)
    end
end