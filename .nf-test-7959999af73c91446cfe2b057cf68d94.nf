// comes from nf-test to store json files
params.nf_test_output  = ""

// include dependencies


// include test process
include { PREMISE } from '/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/workflows/modules/pipeline/premise.nf'

workflow {

    // define custom rules for JSON that will be generated.
    def jsonOutput = createJsonOutput()
    def jsonWorkflowOutput = createJsonWorkflowOutput()

    def input = []

    // run dependencies
    

    // process mapping
    input = []
    
                input[0] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/alleles/S1.alleles.tsv")
                input[1] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/filter/tr-loci.tsv")
                input[2] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/filter/genome-taxa.tsv")
                input[3] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/entropy/samples.tsv")
                input[4] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/alleles/S2.alleles.tsv")
                input[5] = file("/Users/andrew/orca/Project/.claude/worktrees/agent-a26f1e1a56ed44874/tests/workflow/fixtures/entropy/salter-runs.tsv")
                input[6] = 20
                input[7] = 200
                input[8] = 5
                input[9] = 10000
                input[10] = 2000
                input[11] = 1
                input[12] = 0.05
                input[13] = 3
                input[14] = 0.5
                
    //----

    //run process
    PREMISE.run(input.toArray())

    if (PREMISE.output){

        // consumes all named output channels and stores items in a json file
        PREMISE.out.getNames().each { name ->
            serializeChannel(name, PREMISE.out.getProperty(name), jsonOutput, params.nf_test_output)
        }	  

        // consumes all unnamed output channels and stores items in a json file
        def array = PREMISE.out as List<Object>
        def i = 0
        array.each { output ->
            serializeChannel(i, output, jsonOutput, params.nf_test_output)
            i += 1
        }    	

    }

    // get topics

    // finalize test
    workflow.onComplete = {
        def result = [
            success: workflow.success,
            exitStatus: workflow.exitStatus,
            errorMessage: workflow.errorMessage,
            errorReport: workflow.errorReport
        ]
        new File("${params.nf_test_output}/workflow.json").text = jsonWorkflowOutput.toJson(result)
        
    }
}

def serializeChannel(name, channel, jsonOutput, outputDir) {
    def _name = name
    def list = [ ]
    channel.subscribe(
        onNext: { entry ->
            list.add(entry)
        },
        onComplete: {
            def map = new HashMap()
            map[_name] = list
            def filename = "${outputDir}/output_${_name}.json"
            new File(filename).text = jsonOutput.toJson(map)		  		
        } 
    )
}

def serializeTopic(name, topic, jsonOutput, outputDir) {
    def list = [ ]
    topic.subscribe(
        onNext: { entry ->
            list.add(entry)
        },
        onComplete: {
            def map = new HashMap()
            map[name] = list
            def filename = "${outputDir}/topic_${name}.json"
            new File(filename).text = jsonOutput.toJson(map)		  		
        } 
    )
}

def createJsonOutput(_input = null) {
    // _input is needed because a closure is provided to all functions called in the process
    return [
        toJson: { obj ->
            def converted = convertPathsToStrings(obj)
            return groovy.json.JsonOutput.toJson(converted)
        }
    ]
}

def convertPathsToStrings(obj) {
    if (obj instanceof java.nio.file.Path) {
        return obj.toAbsolutePath().toString()
    } else if (obj instanceof Map) {
        return obj.collectEntries { k, v -> [k, convertPathsToStrings(v)] }
    } else if (obj instanceof Collection) {
        return obj.collect { it -> convertPathsToStrings(it) }
    } else {
        return obj
    }
}

def createJsonWorkflowOutput(_input = null) {
    // _input is needed because a closure is provided to all functions called in the workflow
    return [
        toJson: { obj ->
            def filtered = removeNullValues(obj)
            return groovy.json.JsonOutput.toJson(filtered)
        }
    ]
}

def removeNullValues(obj) {
    if (obj instanceof Map) {
        return obj.findAll { _k, v -> v != null }.collectEntries { k, v -> [k, removeNullValues(v)] }
    } else if (obj instanceof Collection) {
        return obj.findAll { it -> it != null }.collect { it -> removeNullValues(it) }
    } else {
        return obj
    }
}