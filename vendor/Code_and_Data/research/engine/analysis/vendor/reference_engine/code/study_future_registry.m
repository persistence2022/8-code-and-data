classdef study_future_registry < handle

    properties
        Futures = {}
    end
    methods
        function cancelAndWait(obj)
            for i=1:numel(obj.Futures)
                f=obj.Futures{i};
                try,if ~isempty(f)&&~strcmp(f.State,'finished'),cancel(f);end;catch,end
            end
            for i=1:numel(obj.Futures)
                try,if ~isempty(obj.Futures{i}),wait(obj.Futures{i});end;catch,end
            end
        end
    end
end
