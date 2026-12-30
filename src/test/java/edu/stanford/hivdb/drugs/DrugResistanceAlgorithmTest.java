package edu.stanford.hivdb.drugs;

import org.apache.commons.io.IOUtils;
import org.junit.Test;

import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm;
import edu.stanford.hivdb.drugresistance.algorithm.DrugResistanceAlgorithm.InvalidAlgorithmException;
import edu.stanford.hivdb.drugresistance.algorithm.SIREnum;
import edu.stanford.hivdb.testutils.TestVirus;

import static org.junit.Assert.*;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;

import edu.stanford.hivdb.testutils.TestUtils;

public class DrugResistanceAlgorithmTest {
	
    private final static TestVirus hiv = TestVirus.getInstance();
    private static DrugResistanceAlgorithm<TestVirus> algorithm;
    
    
    @Test
    public void testDrugResistanceAlgorithm() throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	DrugResistanceAlgorithm<TestVirus> algo = new DrugResistanceAlgorithm<TestVirus>(
    			hiv, xmlText);
    	
    	assertNotNull(algo);
    }
    
    @Test
    public void testDrugResistanceAlgorithm2() throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	DrugResistanceAlgorithm<TestVirus> algo = new DrugResistanceAlgorithm<TestVirus>(
    			"HIVDB_9.2", hiv, xmlText);
    	
    	assertNotNull(algo);
    }

    @Test
    public void testDrugResistanceAlgorithm3() throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	DrugResistanceAlgorithm<TestVirus> algo = new DrugResistanceAlgorithm<TestVirus>(
    			"HIVDB_9.2", "HIVDB", "9.2", "2022-10-25", hiv, xmlText);
    	
    	assertNotNull(algo);
    }
    
    private static String getInvalidMessage(String name, String text, String replacement) throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
    	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	assertTrue(text, xmlText.contains(text));
    	String invalid = xmlText.replace(text, replacement);
    	return assertThrows(
    		InvalidAlgorithmException.class,
    		() -> new DrugResistanceAlgorithm<>(name, hiv, invalid)
    	).getMessage();
    }

    private static void assertInvalid(String expected, String text, String replacement) throws IOException {
    	assertEquals("Invalid ASI XML of algorithm \"mine\"" + expected, getInvalidMessage("mine", text, replacement));
    }

    @Test
    public void testInvalidXml() throws IOException {
    	String notASI = ": Not a Stanford resistance analysis XML file: ";
    	assertInvalid(
    		notASI + "Error on line 4281 of document  : XML document structures must start and end within the same entity.",
    		"</ALGORITHM>", "");
    	assertInvalid(
    		notASI + "Error on line 28 of document  : The content of element type \"LEVEL_DEFINITION\" is incomplete, " +
    		"it must match \"(ORDER,ORIGINAL,SIR)\".",
    		"<SIR>S</SIR>", "");
    	assertInvalid(
    		notASI + "External entities other than the ASI DTDs are not allowed",
    		"ASI2.", "ASI9.");
    }

    @Test
    public void testInvalidDefinition() throws IOException {
    	assertInvalid(
    		": PX has not been defined as a drugClass.",
    		"<DRUGCLASSLIST>PI</DRUGCLASSLIST>", "<DRUGCLASSLIST>PX</DRUGCLASSLIST>");
    	assertInvalid(": For input string: \"x\"", "<ORDER>2</ORDER>", "<ORDER>x</ORDER>");
    }

    @Test
    public void testInvalidRule() throws IOException {
    	assertInvalid(
    		": Invalid condition statement: SCORE FORM (9999A => 0), [1,7] expecting: 'FROM'",
    		"SCORE FROM (", "SCORE FORM (");
    	// the reason comes after a long rule
    	String message = getInvalidMessage("mine", "=> 30", "=> thirty");
    	assertTrue(message, message.length() < 1100);
    	assertTrue(message, message.contains(" ... "));
    	assertTrue(message, message.endsWith("Unknown token: t"));
    }

    @Test
    public void testInvalidAlgorithmWithoutName() throws IOException {
    	assertEquals(
    		"Invalid ASI XML: PX has not been defined as a drugClass.",
    		getInvalidMessage(null, "<DRUGCLASSLIST>PI</DRUGCLASSLIST>", "<DRUGCLASSLIST>PX</DRUGCLASSLIST>"));
    }

    @Test
    public void testAlgorithmWithoutXml() {
    	InvalidAlgorithmException exc = assertThrows(
    		InvalidAlgorithmException.class, () -> new DrugResistanceAlgorithm<>("mine", hiv, null));
    	assertEquals("Invalid ASI XML of algorithm \"mine\"", exc.getMessage());
    }

    private static void initInstance() throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	algorithm = new DrugResistanceAlgorithm<TestVirus>(
    			hiv, xmlText);
    }
    static {
    	try {
			initInstance();
		} catch (IOException e) {
			// TODO Auto-generated catch block
			e.printStackTrace();
		}
    }
    
    @Test
    public void testGetName() {
    	assertEquals(algorithm.getName(), "HIVDB_9.2");
    }
    
    @Test
    public void testGetDisplay() {
    	assertEquals(algorithm.getDisplay(), "HIVDB 9.2");
    }
    
    @Test
    public void testName() {
    	assertEquals(algorithm.getName(), algorithm.name());
    }
    
    @Test
    public void testGetFamily() {
    	assertEquals(algorithm.getFamily(), "HIVDB");
    }
    
    @Test
    public void testGetVersion() {
    	assertEquals(algorithm.getVersion(), "9.2");
    }
    
    @Test
    public void testGetPublishDate() {
    	assertEquals(algorithm.getPublishDate(), "2022-10-25");
    }
    
    @Test
    public void testGetOriginalLevelText() {
    	assertEquals(algorithm.getOriginalLevelText(), "Susceptible");
    }
    
    @Test
    public void testGetOriginalLevelSIR() {
    	assertEquals(algorithm.getOriginalLevelSIR(), SIREnum.S);
    }
    
    @Test
    public void testGetASIGene() {
    	assertEquals(algorithm.getASIGene(hiv.getGene("HIV1PR")).getName(), "PR");
    }
    
    @Test
    public void testGetXMLText() throws IOException {
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	assertEquals(algorithm.getXMLText(), xmlText);
    }
    
    @Test
    public void testGetEnumCompatName() throws IOException {
    	assertEquals(algorithm.getEnumCompatName(), "HIVDB_9_2");
    	
    	InputStream stream = TestUtils.readTestResource("testvirus/hiv1/algorithms/HIVDB_9.2.xml");
   	 	String xmlText = IOUtils.toString(stream, StandardCharsets.UTF_8);
    	DrugResistanceAlgorithm<TestVirus> algo = new DrugResistanceAlgorithm<TestVirus>(
    			"9", "HIVDB", "9.2", "2022-10-25", hiv, xmlText);
    	
    	assertEquals(algo.getEnumCompatName(), "_9");
    }
    
    @Test
    public void testToString() {
    	assertEquals(algorithm.toString(), algorithm.name());
    }
}